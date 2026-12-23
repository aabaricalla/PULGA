#!/usr/bin/env python3
"""
bin/bam_continuity_audit.py (PULGA v1.3.0)
Auditoría de variantes BAM sobre todo el ensamble (SNVs + indels) y detección
de caídas de contiguidad por picos internos de hard-clipping / soft-clipping.

- Por defecto opera en modo diagnóstico/reporte (no edita el FASTA).
- Con --curate-whole-assembly aplica correcciones inequívocas (AF >= --min-af, depth >= --min-depth).
- Excluye automáticamente la ventana del cierre circular [0..origin_margin] y [L-origin_margin..L]
  para alertar exclusivamente quiebres internos reales.
"""
import argparse
import json
import os
import shutil
from collections import Counter


def load_fasta(path):
    seqs = {}
    order = []
    cur = None
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                cur = line[1:].split()[0]
                order.append(cur)
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.upper())
    return order, {k: "".join(v) for k, v in seqs.items()}


def write_fasta(path, order, seqs):
    with open(path, "w") as f:
        for k in order:
            s = seqs[k]
            f.write(f">{k}\n")
            for i in range(0, len(s), 80):
                f.write(s[i : i + 80] + "\n")


def is_internal_position(pos, seq_len, circular, origin_margin=250):
    if not circular:
        return True
    if seq_len <= 2 * origin_margin:
        return False
    return origin_margin <= pos <= (seq_len - origin_margin)


def audit_bam(
    fasta_path,
    bam_path,
    sample_id,
    out_prefix,
    min_af=0.70,
    min_depth=10,
    min_mapq=10,
    origin_margin=250,
    circular=True,
    curate_whole=False,
):
    import pysam

    order, seqs = load_fasta(fasta_path)
    bam = pysam.AlignmentFile(bam_path, "rb")

    clip_bins = Counter()
    total_mapped = 0
    hard_clipped = 0
    soft_clipped = 0

    for aln in bam.fetch(until_eof=True):
        if aln.is_unmapped or aln.is_secondary:
            continue
        total_mapped += 1
        ct = aln.cigartuples or []
        if any(op == 5 and ln >= 50 for op, ln in ct):
            hard_clipped += 1
        if any(op == 4 and ln >= 100 for op, ln in ct):
            soft_clipped += 1
        ctg = aln.reference_name
        seq_len = len(seqs.get(ctg, ""))
        if ct and seq_len > 0:
            if ct[0][0] in (4, 5) and ct[0][1] >= 100:
                if is_internal_position(aln.reference_start, seq_len, circular, origin_margin):
                    clip_bins[(ctg, (aln.reference_start // 50) * 50)] += 1
            if ct[-1][0] in (4, 5) and ct[-1][1] >= 100:
                if is_internal_position(aln.reference_end, seq_len, circular, origin_margin):
                    clip_bins[(ctg, (aln.reference_end // 50) * 50)] += 1

    variants = []
    low_depth_bp = 0
    for ctg in order:
        seq = seqs[ctg]
        if ctg not in bam.references:
            continue
        for col in bam.pileup(ctg, stepper="nofilter", min_mapping_quality=min_mapq, truncate=True, max_depth=500):
            pos = col.reference_pos
            if pos >= len(seq):
                continue
            ref_b = seq[pos]
            bases = Counter()
            ins_seqs = Counter()
            del_lens = Counter()
            cov = 0
            for pr in col.pileups:
                if pr.alignment.is_unmapped or pr.alignment.is_secondary or pr.alignment.is_supplementary:
                    continue
                cov += 1
                if pr.is_del:
                    continue
                if pr.indel > 0 and pr.query_position is not None:
                    qpos = pr.query_position
                    ins_seq = pr.alignment.query_sequence[qpos : qpos + 1 + pr.indel].upper()
                    ins_seqs[ins_seq] += 1
                elif pr.indel < 0:
                    del_lens[-pr.indel] += 1
                elif pr.query_position is not None:
                    bases[pr.alignment.query_sequence[pr.query_position].upper()] += 1

            if cov < min_depth:
                low_depth_bp += 1
                continue

            # Check INS
            if ins_seqs:
                top_ins, c_ins = ins_seqs.most_common(1)[0]
                af = c_ins / cov
                if af >= min_af:
                    variants.append({
                        "chrom": ctg, "pos": pos + 1, "ref": ref_b, "alt": top_ins,
                        "type": "INS", "depth": cov, "af": round(af, 4),
                    })
                    continue
            # Check DEL
            if del_lens:
                top_dlen, c_del = del_lens.most_common(1)[0]
                af = c_del / cov
                if af >= min_af and pos + 1 + top_dlen <= len(seq):
                    ref_slice = seq[pos : pos + 1 + top_dlen]
                    variants.append({
                        "chrom": ctg, "pos": pos + 1, "ref": ref_slice, "alt": ref_b,
                        "type": "DEL", "depth": cov, "af": round(af, 4),
                    })
                    continue
            # Check SNV
            if bases:
                top_b, c_b = bases.most_common(1)[0]
                af = c_b / cov
                if top_b != ref_b and top_b in "ACGT" and af >= min_af:
                    variants.append({
                        "chrom": ctg, "pos": pos + 1, "ref": ref_b, "alt": top_b,
                        "type": "SNV", "depth": cov, "af": round(af, 4),
                    })

    bam.close()

    min_hs_reads = max(10, int(0.15 * max(1, total_mapped)))
    hotspots = [
        {"chrom": k[0], "bin_start": k[1], "bin_end": k[1] + 50, "clipped_reads": v}
        for k, v in clip_bins.most_common(10)
        if v >= min_hs_reads
    ]

    # Write VCFv4.2
    vcf_path = f"{out_prefix}_bam_variants.vcf"
    with open(vcf_path, "w") as vf:
        vf.write("##fileformat=VCFv4.2\n")
        vf.write("##source=PULGA_bam_continuity_audit_v1.3.0\n")
        vf.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        vf.write('##INFO=<ID=AF,Number=1,Type=Float,Description="Allele frequency">\n')
        vf.write('##INFO=<ID=VTYPE,Number=1,Type=String,Description="Variant type">\n')
        vf.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for v in variants:
            vf.write(
                f"{v['chrom']}\t{v['pos']}\t.\t{v['ref']}\t{v['alt']}\t.\tPASS\t"
                f"DP={v['depth']};AF={v['af']};VTYPE={v['type']}\n"
            )

    # Write clipping hotspots TSV
    hs_path = f"{out_prefix}_clipping_hotspots.tsv"
    with open(hs_path, "w") as hf:
        hf.write("chrom\tbin_start\tbin_end\tclipped_reads\n")
        for h in hotspots:
            hf.write(f"{h['chrom']}\t{h['bin_start']}\t{h['bin_end']}\t{h['clipped_reads']}\n")

    # Apply edits only if --curate-whole-assembly is explicitly enabled
    out_fasta = f"{out_prefix}_audited.fasta"
    applied = 0
    if curate_whole and variants:
        curated_seqs = dict(seqs)
        # Apply in reverse coordinate order per contig so indices stay valid
        by_ctg = {}
        for v in variants:
            by_ctg.setdefault(v["chrom"], []).append(v)
        for ctg, vlist in by_ctg.items():
            s = curated_seqs[ctg]
            vlist.sort(key=lambda x: x["pos"], reverse=True)
            last_start = len(s) + 1
            for v in vlist:
                idx = v["pos"] - 1
                end = idx + len(v["ref"])
                if end > last_start:
                    continue
                if s[idx:end] == v["ref"]:
                    s = s[:idx] + v["alt"] + s[end:]
                    last_start = idx
                    applied += 1
            curated_seqs[ctg] = s
        write_fasta(out_fasta, order, curated_seqs)
    else:
        shutil.copyfile(fasta_path, out_fasta)

    summary = {
        "sample_id": sample_id,
        "total_bp": sum(len(s) for s in seqs.values()),
        "mapped_reads": total_mapped,
        "hard_clipped_pct": round(100.0 * hard_clipped / max(1, total_mapped), 2),
        "soft_clipped_pct": round(100.0 * soft_clipped / max(1, total_mapped), 2),
        "internal_clipping_hotspots": hotspots,
        "residual_snvs": sum(1 for v in variants if v["type"] == "SNV"),
        "residual_indels": sum(1 for v in variants if v["type"] in ("INS", "DEL")),
        "low_depth_bp": low_depth_bp,
        "curate_whole_assembly": curate_whole,
        "applied_edits": applied,
    }
    with open(f"{out_prefix}_bam_audit_summary.json", "w") as jf:
        json.dump(summary, jf, indent=2)
    return summary


def main():
    p = argparse.ArgumentParser(description="PULGA v1.3.0 BAM continuity & whole-assembly variant audit")
    p.add_argument("--fasta", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--sample-id", required=True)
    p.add_argument("--out-prefix", required=True)
    p.add_argument("--min-af", type=float, default=0.70)
    p.add_argument("--min-depth", type=int, default=10)
    p.add_argument("--min-mapq", type=int, default=10)
    p.add_argument("--origin-margin", type=int, default=250)
    p.add_argument("--linear", action="store_true", help="Treat contigs as linear (do not mask origin)")
    p.add_argument("--curate-whole-assembly", action="store_true")
    args = p.parse_args()

    s = audit_bam(
        fasta_path=args.fasta,
        bam_path=args.bam,
        sample_id=args.sample_id,
        out_prefix=args.out_prefix,
        min_af=args.min_af,
        min_depth=args.min_depth,
        min_mapq=args.min_mapq,
        origin_margin=args.origin_margin,
        circular=not args.linear,
        curate_whole=args.curate_whole_assembly,
    )
    print(
        f"[BAM_AUDIT] {args.sample_id}: SNVs={s['residual_snvs']}, Indels={s['residual_indels']}, "
        f"InternalClipHotspots={len(s['internal_clipping_hotspots'])}, Applied={s['applied_edits']}"
    )


if __name__ == "__main__":
    main()
