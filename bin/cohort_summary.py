#!/usr/bin/env python3
"""
bin/cohort_summary.py (PULGA v1.3.0)
Genera el resumen consolidado de cohorte (cohort_summary.tsv + cohort_summary.md)
al finalizar corridas multi-muestra, con alertas automáticas calibradas en v1.3:
  - HOST_OR_NON_NEMATODE_SUSPECT (atp8 en clados 1-5 o GC > 35% + baja cobertura)
  - UNIFORM_CONCATEMER_SUSPECT (todos los PCGs multiplicados uniformemente >=2x)
  - SEGMENTAL_DUPLICATION (subconjunto de PCGs duplicados/triplicados, estilo OZ178482.1)
  - INTERNAL_CLIPPING_HOTSPOT (desde bam_audit_summary.json)
  - LOW_DEPTH (<15x)
"""
import argparse
import csv
import glob
import json
import os
import re
from collections import Counter


def fasta_stats(path):
    seqs, cur = [], []
    with open(path) as f:
        for line in f:
            l = line.strip()
            if not l:
                continue
            if l.startswith(">"):
                if cur:
                    seqs.append("".join(cur).upper())
                cur = []
            else:
                cur.append(l)
        if cur:
            seqs.append("".join(cur).upper())
    tot = sum(len(s) for s in seqs)
    gc = sum(s.count("G") + s.count("C") for s in seqs)
    return len(seqs), tot, round(100.0 * gc / tot, 2) if tot else 0.0


def parse_gff_pcg_copies(gff_path):
    pcg_copies = Counter()
    trnas, rrnas = 0, 0
    if not gff_path or not os.path.exists(gff_path):
        return pcg_copies, 0, 0
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ft, attrs = p[2], p[8]
            m = re.search(r"(?:Name|gene)=([^;]+)", attrs)
            nm = m.group(1) if m else ""
            if ft == "gene":
                low = re.sub(r"[_-]\d+$", "", nm.lower())
                if any(low.startswith(x) for x in ("atp", "cob", "cox", "nad")):
                    pcg_copies[low] += 1
            elif ft == "tRNA":
                trnas += 1
            elif ft == "rRNA":
                rrnas += 1
    return pcg_copies, trnas, rrnas


def classify_flags(clade, length_bp, gc_pct, mean_depth, pcg_copies, bam_hotspots):
    flags = []
    if mean_depth > 0 and mean_depth < 15.0:
        flags.append("LOW_DEPTH")
    if clade in ("clado_1", "clado_2", "clado_3", "clado_4", "clado_5"):
        if "atp8" in pcg_copies or (gc_pct > 35.0 and mean_depth < 20.0):
            flags.append("HOST_OR_NON_NEMATODE_SUSPECT")
    if pcg_copies:
        vals = list(pcg_copies.values())
        if len(vals) >= 8 and min(vals) >= 2:
            flags.append(f"UNIFORM_CONCATEMER_{min(vals)}X")
        elif max(vals) >= 2 and min(vals) == 1:
            flags.append("SEGMENTAL_DUPLICATION")
    if bam_hotspots > 0:
        flags.append(f"INTERNAL_CLIP_HOTSPOTS({bam_hotspots})")
    return ";".join(flags) if flags else "OK"


def build_cohort_summary(outdir, out_tsv, out_md):
    rows = []
    # Discover sample directories under outdir/<clade>/<sample>
    for clade_dir in sorted(glob.glob(os.path.join(outdir, "*"))):
        if not os.path.isdir(clade_dir) or os.path.basename(clade_dir) in ("pipeline_info", "cohort_summary"):
            continue
        clade = os.path.basename(clade_dir)
        for sdir in sorted(glob.glob(os.path.join(clade_dir, "*"))):
            if not os.path.isdir(sdir):
                continue
            sample = os.path.basename(sdir)
            fa = os.path.join(sdir, f"{sample}.fasta")
            if not os.path.exists(fa):
                fas = (
                    glob.glob(os.path.join(sdir, "09_rotated", "*.fasta"))
                    or glob.glob(os.path.join(sdir, "rotated", "*.fasta"))
                    or glob.glob(os.path.join(sdir, "04_filtered_assembly", "*.fasta"))
                    or glob.glob(os.path.join(sdir, "filtered_assembly", "*.fasta"))
                )
                fa = fas[0] if fas else ""
            if not fa or not os.path.exists(fa):
                continue
            n_ctg, length_bp, gc_pct = fasta_stats(fa)

            gff = os.path.join(sdir, f"{sample}.gff")
            if not os.path.exists(gff):
                gffs = (
                    glob.glob(os.path.join(sdir, "09_rotated", "*.gff"))
                    or glob.glob(os.path.join(sdir, "rotated", "*.gff"))
                    or glob.glob(os.path.join(sdir, "06_mitos_annotation", "result.gff"))
                    or glob.glob(os.path.join(sdir, "mitos_annotation", "result.gff"))
                )
                gff = gffs[0] if gffs else ""
            pcg_copies, trnas, rrnas = parse_gff_pcg_copies(gff)

            mean_depth = 0.0
            stats_candidates = [
                os.path.join(sdir, "12_depth", f"{sample}_assembly_stats.tsv"),
                os.path.join(sdir, f"{sample}_assembly_stats.tsv"),
            ]
            stats_tsv = next((p for p in stats_candidates if os.path.exists(p)), "")
            if stats_tsv:
                with open(stats_tsv) as sf:
                    for line in sf:
                        if "depth" in line.lower() or "profundidad" in line.lower():
                            m = re.search(r"([0-9]+(?:\.[0-9]+)?)", line)
                            if m:
                                mean_depth = float(m.group(1))
                                break

            buscorg_str = ""
            bjsons = (
                glob.glob(os.path.join(sdir, "11_buscorg", "*_buscorg_summary.json"))
                or glob.glob(os.path.join(sdir, "buscorg", "*_buscorg_summary.json"))
            )
            if bjsons:
                try:
                    with open(bjsons[0]) as bf:
                        bd = json.load(bf)
                    buscorg_str = bd.get("pcg_notation", bd.get("short_string", ""))
                except Exception:
                    pass

            bam_hotspots = 0
            ajsons = (
                glob.glob(os.path.join(sdir, "08_homopolymer_curation", "bam_audit", "*_bam_audit_summary.json"))
                or glob.glob(os.path.join(sdir, "bam_audit", "*_bam_audit_summary.json"))
            )
            if ajsons:
                try:
                    with open(ajsons[0]) as af:
                        ad = json.load(af)
                    bam_hotspots = len(ad.get("internal_clipping_hotspots", []))
                except Exception:
                    pass

            flags = classify_flags(clade, length_bp, gc_pct, mean_depth, pcg_copies, bam_hotspots)
            extra_flags = []
            # Revisar procedencia de ensamble y estado de pulido (evitar fallos silenciosos)
            prov_json = os.path.join(sdir, "03_first_assembly", "assembly_provenance.json")
            if os.path.exists(prov_json):
                try:
                    with open(prov_json) as pf:
                        pv = json.load(pf).get("provenance", "")
                    if pv in ("single_assembler_fallback", "flye_last_resort"):
                        extra_flags.append(f"ASSEMBLY_FALLBACK({pv})")
                except Exception:
                    pass
            pol_json = os.path.join(sdir, "05_polishing", "polishing_status.json")
            if os.path.exists(pol_json):
                try:
                    with open(pol_json) as pf:
                        ps = json.load(pf).get("status", "")
                    if ps == "failed_unpolished_fallback":
                        extra_flags.append("POLISHING_FAILED_UNPOLISHED")
                except Exception:
                    pass
            if extra_flags:
                flags = ",".join(extra_flags) if flags == "OK" else f"{flags},{','.join(extra_flags)}"
            rows.append({
                "clade": clade,
                "sample_id": sample,
                "contigs": n_ctg,
                "length_bp": length_bp,
                "gc_pct": gc_pct,
                "mean_depth": round(mean_depth, 1),
                "unique_pcgs": len(pcg_copies),
                "total_pcg_copies": sum(pcg_copies.values()),
                "trnas": trnas,
                "rrnas": rrnas,
                "buscorg": buscorg_str,
                "qc_flags": flags,
            })

    fields = [
        "clade", "sample_id", "contigs", "length_bp", "gc_pct", "mean_depth",
        "unique_pcgs", "total_pcg_copies", "trnas", "rrnas", "buscorg", "qc_flags",
    ]
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    with open(out_md, "w") as mf:
        mf.write(f"# PULGA v1.3.0 — Cohort Summary ({len(rows)} samples)\n\n")
        mf.write("| Clade | Sample | Ctgs | Length (bp) | GC% | Depth | PCGs (unique/tot) | tRNA/rRNA | BUSCOrg | QC Flags |\n")
        mf.write("|---|---|---:|---:|---:|---:|---:|---|---|---|\n")
        for r in rows:
            mf.write(
                f"| {r['clade']} | {r['sample_id']} | {r['contigs']} | {r['length_bp']} | {r['gc_pct']} | "
                f"{r['mean_depth']} | {r['unique_pcgs']}/{r['total_pcg_copies']} | {r['trnas']}/{r['rrnas']} | "
                f"{r['buscorg'] or '-'} | {r['qc_flags']} |\n"
            )
    return rows


def main():
    p = argparse.ArgumentParser(description="PULGA v1.3.0 automatic multi-sample cohort summary")
    p.add_argument("--outdir", required=True)
    p.add_argument("--out-tsv", required=True)
    p.add_argument("--out-md", required=True)
    args = p.parse_args()
    rows = build_cohort_summary(args.outdir, args.out_tsv, args.out_md)
    print(f"[COHORT_SUMMARY] Summarized {len(rows)} sample(s) -> {args.out_tsv}")


if __name__ == "__main__":
    main()
