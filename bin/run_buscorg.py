#!/usr/bin/env python3
"""
bin/run_buscorg.py
------------------
BUSCOrg (BUSCO de Organelas): evaluación de completitud para genomas
mitocondriales (y extensible a cloroplastos/plástidos mediante perfiles JSON)
en modo dual:
  1) Proteínas anotadas (--proteins, ej. de MITOS2/MitoFinder)
  2) Traducción en 6 marcos de lectura del FASTA ensamblado (--fasta)
combinando evidencia de:
  - DIAMOND blastp (archivo --diamond-tsv precalculado o ejecutado en CLI)
  - HMMER 3.4 hmmsearch (contra perfiles HMM de BUSCOrg)
  - Infernal 1.1.5 cmsearch opcional (--cm-dir) para rRNAs y tRNAs

Salidas:
  - <prefix>_buscorg_short_summary.txt
  - <prefix>_buscorg_per_gene.tsv
  - <prefix>_buscorg_summary.json
  - <prefix>_combined_candidates.faa (opcional con --emit-candidates-only)
"""

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Seq import Seq


GENE_ALIASES = {
    "ATP6": "atp6", "AT6": "atp6",
    "ATP8": "atp8", "AT8": "atp8",
    "COB": "cob", "CYTB": "cob", "CYB": "cob",
    "COX1": "cox1", "CO1": "cox1", "COI": "cox1",
    "COX2": "cox2", "CO2": "cox2", "COII": "cox2",
    "COX3": "cox3", "CO3": "cox3", "COIII": "cox3",
    "NAD1": "nad1", "ND1": "nad1",
    "NAD2": "nad2", "ND2": "nad2",
    "NAD3": "nad3", "ND3": "nad3",
    "NAD4": "nad4", "ND4": "nad4",
    "NAD4L": "nad4l", "ND4L": "nad4l",
    "NAD5": "nad5", "ND5": "nad5",
    "NAD6": "nad6", "ND6": "nad6",
}


def normalize_gene(name: str) -> str:
    if not name:
        return ""
    for tok in re.split(r"[\s|;:,\-/]+", name.strip()):
        u = tok.upper()
        if u in GENE_ALIASES:
            return GENE_ALIASES[u]
        for sub in u.split("_"):
            if sub in GENE_ALIASES:
                return GENE_ALIASES[sub]
    return ""


def resolve_lineage_profile(lineage: str, clade: str, profiles_dir: Path) -> Path:
    lin = (lineage or "auto").strip().lower()
    if lin == "auto":
        c = (clade or "").strip().lower()
        # Clado 1 de nematodos (ej. Trichinella, Dioctophyme) conserva atp8 -> metazoa_mt_13
        if c in {"1", "clado_1", "clade_1", "clado 1", "clade 1"}:
            lin = "metazoa_mt_13"
        elif any(k in c for k in ("2", "3", "4", "5", "clado_c", "clade_c")) or c == "c":
            lin = "nematoda_mt_12"
        else:
            lin = "metazoa_mt_13"
    cand = profiles_dir / f"{lin}.json"
    if not cand.exists():
        raise FileNotFoundError(f"Perfil BUSCOrg no encontrado: {cand}")
    return cand


def extract_6frame_orfs(fasta_path: Path, genetic_code: int = 5, min_aa: int = 30):
    """Traduce cada contig en 6 marcos de lectura y extrae ORFs >= min_aa."""
    orfs = []
    if not fasta_path or not fasta_path.exists() or fasta_path.stat().st_size == 0:
        return orfs
    for rec in SeqIO.parse(str(fasta_path), "fasta"):
        seq = rec.seq.upper()
        seq_len = len(seq)
        if seq_len < min_aa * 3:
            continue
        for strand_label, s in [("fwd", seq), ("rev", seq.reverse_complement())]:
            for frame in range(3):
                sub = s[frame:]
                trim_len = (len(sub) // 3) * 3
                if trim_len < min_aa * 3:
                    continue
                aa = str(sub[:trim_len].translate(table=genetic_code, to_stop=False))
                aa_pos = 0
                for seg in aa.split("*"):
                    if len(seg) >= min_aa:
                        nt_start = frame + aa_pos * 3
                        nt_end = nt_start + len(seg) * 3
                        orf_id = f"6frame|{rec.id}|{strand_label}{frame+1}|{nt_start}-{nt_end}"
                        orfs.append((orf_id, rec.id, "6frame", seg, 0))
                    aa_pos += len(seg) + 1
    return orfs


def load_annotated_proteins(proteins_path: Path):
    prots = []
    if not proteins_path or not proteins_path.exists() or proteins_path.stat().st_size == 0:
        return prots
    for idx, rec in enumerate(SeqIO.parse(str(proteins_path), "fasta"), 1):
        raw_seq = str(rec.seq).upper().strip()
        trimmed = raw_seq.rstrip("*")
        internal_stops = trimmed.count("*")
        clean_seq = trimmed.replace("*", "X")
        if len(clean_seq) < 15:
            continue
        pid = f"annot|{rec.id}"
        prots.append((pid, rec.id, "annotated", clean_seq, internal_stops))
    return prots


def write_candidates_fasta(annotated_prots, orfs_6frame, out_faa: Path):
    meta_map = {}
    with open(out_faa, "w", encoding="utf-8") as fh:
        for pid, orig_id, src, seq, stops in annotated_prots + orfs_6frame:
            fh.write(f">{pid}\n{seq}\n")
            meta_map[pid] = {
                "orig_id": orig_id,
                "source": src,
                "length_aa": len(seq),
                "internal_stops": stops,
            }
    return meta_map


def parse_diamond_tsv(tsv_path: Path, max_evalue: float = 1e-3):
    """Parsea outfmt6 (qseqid sseqid pident length qlen slen evalue bitscore)."""
    hits = defaultdict(list)
    if not tsv_path or not tsv_path.exists() or tsv_path.stat().st_size == 0:
        return hits
    with open(tsv_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            qid, sid = parts[0], parts[1]
            pident = float(parts[2])
            aln_len = int(parts[3])
            qlen = int(parts[4])
            slen = int(parts[5])
            evalue = float(parts[6])
            bitscore = float(parts[7])
            if evalue > max_evalue:
                continue
            gene = normalize_gene(sid)
            if not gene:
                continue
            cov = min(1.0, aln_len / slen) if slen > 0 else 0.0
            hits[gene].append({
                "qid": qid,
                "sid": sid,
                "pident": pident,
                "aln_len": aln_len,
                "qlen": qlen,
                "slen": slen,
                "cov": cov,
                "evalue": evalue,
                "bitscore": bitscore,
            })
    return hits


def run_hmmsearch(candidates_faa: Path, hmm_db: Path, max_evalue: float = 1e-3, cpus: int = 2):
    hits = defaultdict(list)
    if not hmm_db.exists() or not candidates_faa.exists() or candidates_faa.stat().st_size == 0:
        return hits
    with tempfile.TemporaryDirectory() as td:
        domtbl = Path(td) / "hmm.domtblout"
        cmd = [
            "hmmsearch", "--cpu", str(cpus),
            "-E", str(max_evalue),
            "--domtblout", str(domtbl),
            str(hmm_db), str(candidates_faa),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0 or not domtbl.exists():
            return hits
        with open(domtbl, "r", encoding="utf-8") as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                cols = line.split()
                if len(cols) < 22:
                    continue
                qid = cols[0]
                qlen = int(cols[2])
                gene = normalize_gene(cols[3]) or cols[3].lower()
                hmm_len = int(cols[5])
                evalue = float(cols[6])
                bitscore = float(cols[7])
                hmm_from = int(cols[15])
                hmm_to = int(cols[16])
                cov = min(1.0, (hmm_to - hmm_from + 1) / hmm_len) if hmm_len > 0 else 0.0
                if evalue <= max_evalue:
                    hits[gene].append({
                        "qid": qid,
                        "qlen": qlen,
                        "hmm_len": hmm_len,
                        "cov": cov,
                        "evalue": evalue,
                        "bitscore": bitscore,
                    })
    return hits


def run_cmsearch_rnas(fasta_path: Path, cm_dir: Path, expected_rrnas, expected_trnas, cpus: int = 2):
    """Evalúa rRNAs y tRNAs mediante Infernal cmsearch contra los modelos .cm."""
    found = {}
    if not cm_dir or not cm_dir.is_dir() or not fasta_path.exists():
        return found
    expected_all = set(expected_rrnas) | set(expected_trnas)
    with tempfile.TemporaryDirectory() as td:
        for cm_file in sorted(cm_dir.glob("*.cm")):
            stem = cm_file.stem
            # Mapear nombres de archivos .cm de MITOS2 (ej. trnF-1.cm -> trnF, rrnL-1.cm -> rrnL)
            base_name = stem.split("-")[0]
            if base_name not in expected_all:
                continue
            tbl = Path(td) / f"{stem}.tbl"
            cmd = [
                "cmsearch", "--cpu", str(cpus),
                "--noali", "-E", "1e-2",
                "--tblout", str(tbl),
            ]
            # Divergent/AT-rich metazoan rRNAs (e.g. nematodes) are rejected by CM CYK banding;
            # --hmmonly evaluates the calibrated pHMM of the CM in <0.1s with strong E-values (~1e-30).
            if base_name in expected_rrnas:
                cmd.append("--hmmonly")
            cmd.extend([str(cm_file), str(fasta_path)])
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0 or not tbl.exists():
                continue
            best_score = 0.0
            best_ev = 1.0
            copies = 0
            with open(tbl, "r", encoding="utf-8") as fh:
                for line in fh:
                    if not line.strip() or line.startswith("#"):
                        continue
                    cols = line.split()
                    if len(cols) < 16:
                        continue
                    score = float(cols[14])
                    ev = float(cols[15])
                    copies += 1
                    if score > best_score:
                        best_score = score
                        best_ev = ev
            if copies > 0:
                found[base_name] = {
                    "copies": copies,
                    "bitscore": best_score,
                    "evalue": best_ev,
                }
    return found


def classify_pcgs(profile: dict, meta_map: dict, diamond_hits: dict, hmm_hits: dict):
    """Clasifica cada PCG del perfil en S (Single), D (Duplicated), F (Fragmented) o M (Missing)."""
    min_comp = float(profile.get("min_complete_cov", 0.80))
    min_frag = float(profile.get("min_fragment_cov", 0.20))

    per_gene = []
    counts = {"S": 0, "D": 0, "F": 0, "M": 0}

    for gene, ginfo in profile["pcgs"].items():
        ref_med = float(ginfo.get("median_len", 150))
        d_list = diamond_hits.get(gene, [])
        h_list = hmm_hits.get(gene, [])

        # Agrupar evidencia por candidato (qid)
        by_qid = {}
        for h in d_list:
            q = h["qid"]
            if q not in by_qid or h["bitscore"] > by_qid[q].get("d_bitscore", -1):
                by_qid.setdefault(q, {})
                by_qid[q].update({
                    "d_cov": h["cov"],
                    "d_evalue": h["evalue"],
                    "d_bitscore": h["bitscore"],
                    "d_pident": h["pident"],
                })
        for h in h_list:
            q = h["qid"]
            if q not in by_qid or h["bitscore"] > by_qid[q].get("h_bitscore", -1):
                by_qid.setdefault(q, {})
                by_qid[q].update({
                    "h_cov": h["cov"],
                    "h_evalue": h["evalue"],
                    "h_bitscore": h["bitscore"],
                })

        if not by_qid:
            counts["M"] += 1
            per_gene.append({
                "gene": gene,
                "category": "PCG",
                "status": "M",
                "source": "none",
                "evidence": "NONE",
                "protein_id": "-",
                "length_aa": 0,
                "ref_median_aa": int(ref_med),
                "coverage_pct": 0.0,
                "diamond_evalue": "-",
                "hmm_evalue": "-",
                "internal_stops": 0,
                "copies": 0,
            })
            continue

        # Preferir candidatos 'annotated' sobre '6frame' si ambos cumplen, para evitar falsos duplicados
        scored = []
        for qid, ev in by_qid.items():
            m = meta_map.get(qid, {"orig_id": qid, "source": "annotated", "length_aa": 0, "internal_stops": 0})
            len_ratio = min(1.0, m["length_aa"] / ref_med) if ref_med > 0 else 0.0
            best_cov = max(ev.get("d_cov", 0.0), ev.get("h_cov", 0.0), len_ratio if ("d_cov" in ev and "h_cov" in ev) else 0.0)
            has_d = "d_evalue" in ev
            has_h = "h_evalue" in ev
            evidence = "DIAMOND+HMM" if (has_d and has_h) else ("DIAMOND" if has_d else "HMM")
            is_complete = (best_cov >= min_comp) and (m["internal_stops"] == 0)
            is_frag = (not is_complete) and (best_cov >= min_frag)
            scored.append({
                "qid": qid,
                "orig_id": m["orig_id"],
                "source": m["source"],
                "length_aa": m["length_aa"],
                "internal_stops": m["internal_stops"],
                "cov": best_cov,
                "evidence": evidence,
                "d_evalue": ev.get("d_evalue"),
                "h_evalue": ev.get("h_evalue"),
                "rank_score": (2 if evidence == "DIAMOND+HMM" else 1, 1 if m["source"] == "annotated" else 0, best_cov, ev.get("d_bitscore", 0) + ev.get("h_bitscore", 0)),
                "is_complete": is_complete,
                "is_frag": is_frag,
            })

        scored.sort(key=lambda x: x["rank_score"], reverse=True)
        best = scored[0]

        # Contar copias completas dentro de la misma fuente primaria (evita contar annot + 6frame del mismo locus como D)
        primary_src = best["source"]
        complete_same_src = [x for x in scored if x["source"] == primary_src and x["is_complete"]]

        if len(complete_same_src) >= 2:
            status = "D"
            copies = len(complete_same_src)
        elif len(complete_same_src) == 1:
            status = "S"
            copies = 1
        elif best["is_frag"] or best["cov"] > 0:
            status = "F"
            copies = 1
        else:
            status = "M"
            copies = 0

        counts[status] += 1
        per_gene.append({
            "gene": gene,
            "category": "PCG",
            "status": status,
            "source": best["source"],
            "evidence": best["evidence"],
            "protein_id": best["orig_id"],
            "length_aa": best["length_aa"],
            "ref_median_aa": int(ref_med),
            "coverage_pct": round(best["cov"] * 100.0, 1),
            "diamond_evalue": f"{best['d_evalue']:.2e}" if best["d_evalue"] is not None else "-",
            "hmm_evalue": f"{best['h_evalue']:.2e}" if best["h_evalue"] is not None else "-",
            "internal_stops": best["internal_stops"],
            "copies": copies,
        })

    return counts, per_gene


def format_busco_string(counts: dict, total_n: int) -> str:
    if total_n <= 0:
        return "C:0.0%[S:0.0%,D:0.0%],F:0.0%,M:0.0%,n:0"
    c = counts["S"] + counts["D"]
    return (
        f"C:{c/total_n*100:.1f}%"
        f"[S:{counts['S']/total_n*100:.1f}%,D:{counts['D']/total_n*100:.1f}%],"
        f"F:{counts['F']/total_n*100:.1f}%,"
        f"M:{counts['M']/total_n*100:.1f}%,"
        f"n:{total_n}"
    )


def main():
    parser = argparse.ArgumentParser(description="BUSCOrg: evaluación de completitud organelar (DIAMOND + HMMER + Infernal).")
    parser.add_argument("--fasta", required=True, help="FASTA del ensamble organelar")
    parser.add_argument("--proteins", default="", help="FASTA opcional de proteínas anotadas (.faa)")
    parser.add_argument("--diamond-tsv", default="", help="Salida precalculada de DIAMOND blastp (outfmt 6)")
    parser.add_argument("--lineage", default="auto", help="Perfil de linaje (auto, nematoda_mt_12, metazoa_mt_13, ...)")
    parser.add_argument("--clade", default="", help="Clado taxonómico (para auto-selección de perfil)")
    parser.add_argument("--profiles-dir", default="resources/buscorg_profiles", help="Directorio de perfiles BUSCOrg")
    parser.add_argument("--cm-dir", default="", help="Directorio opcional con modelos Infernal .cm (ej. Metazoa_RefSeq235/ncRNA)")
    parser.add_argument("--genetic-code", type=int, default=5, help="Código genético para traducción en 6 marcos")
    parser.add_argument("--cpus", type=int, default=2, help="Hilos para hmmsearch/cmsearch")
    parser.add_argument("--out-prefix", required=True, help="Prefijo de archivos de salida")
    parser.add_argument("--emit-candidates-only", default="", help="Solo genera el FASTA dual de candidatos (para paso previo DIAMOND)")
    args = parser.parse_args()

    fasta_path = Path(args.fasta)
    proteins_path = Path(args.proteins) if args.proteins else None
    profiles_dir = Path(args.profiles_dir)

    annot_prots = load_annotated_proteins(proteins_path) if proteins_path else []
    orfs_6frame = extract_6frame_orfs(fasta_path, genetic_code=args.genetic_code, min_aa=30)

    if args.emit_candidates_only:
        cand_path = Path(args.emit_candidates_only)
        write_candidates_fasta(annot_prots, orfs_6frame, cand_path)
        print(f"[BUSCOrg] Candidatos generados: {len(annot_prots)} anotados + {len(orfs_6frame)} ORFs 6-marcos -> {cand_path}")
        return

    profile_path = resolve_lineage_profile(args.lineage, args.clade, profiles_dir)
    profile = json.loads(profile_path.read_text(encoding="utf-8"))
    hmm_db = profiles_dir / "hmms" / "all_pcgs.hmm"

    with tempfile.TemporaryDirectory() as td:
        cand_faa = Path(td) / "candidates.faa"
        meta_map = write_candidates_fasta(annot_prots, orfs_6frame, cand_faa)
        d_hits = parse_diamond_tsv(Path(args.diamond_tsv), max_evalue=profile.get("max_evalue", 1e-3)) if args.diamond_tsv else {}
        h_hits = run_hmmsearch(cand_faa, hmm_db, max_evalue=profile.get("max_evalue", 1e-3), cpus=args.cpus)

    pcg_counts, per_gene = classify_pcgs(profile, meta_map, d_hits, h_hits)
    n_pcgs = len(profile["pcgs"])
    busco_pcg_str = format_busco_string(pcg_counts, n_pcgs)

    # Evaluación complementaria opcional de rRNAs/tRNAs vía Infernal
    rna_summary = None
    if args.cm_dir and Path(args.cm_dir).is_dir():
        rna_found = run_cmsearch_rnas(
            fasta_path, Path(args.cm_dir),
            profile.get("rrnas", []), profile.get("trnas", []),
            cpus=args.cpus,
        )
        rrna_hits = sum(1 for r in profile.get("rrnas", []) if r in rna_found)
        trna_hits = sum(1 for t in profile.get("trnas", []) if t in rna_found)
        total_rna = len(profile.get("rrnas", [])) + len(profile.get("trnas", []))
        rna_summary = {
            "rrna_found": rrna_hits,
            "rrna_expected": len(profile.get("rrnas", [])),
            "trna_found": trna_hits,
            "trna_expected": len(profile.get("trnas", [])),
            "total_genes_found": pcg_counts["S"] + pcg_counts["D"] + rrna_hits + trna_hits,
            "total_genes_expected": n_pcgs + total_rna,
        }
        for rname in profile.get("rrnas", []) + profile.get("trnas", []):
            info = rna_found.get(rname)
            cat = "rRNA" if rname in profile.get("rrnas", []) else "tRNA"
            st = ("D" if info["copies"] >= 2 else "S") if info else "M"
            per_gene.append({
                "gene": rname,
                "category": cat,
                "status": st,
                "source": "infernal_cm" if info else "none",
                "evidence": "INFERNAL_CM" if info else "NONE",
                "protein_id": "-",
                "length_aa": 0,
                "ref_median_aa": 0,
                "coverage_pct": 100.0 if info else 0.0,
                "diamond_evalue": "-",
                "hmm_evalue": f"{info['evalue']:.2e}" if info else "-",
                "internal_stops": 0,
                "copies": info["copies"] if info else 0,
            })

    # Escribir TSV por gen
    tsv_path = Path(f"{args.out_prefix}_buscorg_per_gene.tsv")
    cols = [
        "gene", "category", "status", "source", "evidence", "protein_id",
        "length_aa", "ref_median_aa", "coverage_pct", "diamond_evalue",
        "hmm_evalue", "internal_stops", "copies",
    ]
    with open(tsv_path, "w", encoding="utf-8") as fh:
        fh.write("\t".join(cols) + "\n")
        for row in per_gene:
            fh.write("\t".join(str(row[c]) for c in cols) + "\n")

    # Escribir JSON resumen
    summary_payload = {
        "tool": "BUSCOrg",
        "version": "1.0.0",
        "lineage": profile["lineage"],
        "organelle_type": profile.get("organelle_type", "mitochondrion"),
        "pcg_notation": busco_pcg_str,
        "pcg_counts": pcg_counts,
        "pcg_expected": n_pcgs,
        "annotated_only_missing_recovered_by_6frame": [
            r["gene"] for r in per_gene if r["category"] == "PCG" and r["source"] == "6frame" and r["status"] in {"S", "D"}
        ],
        "rna_summary": rna_summary,
    }
    json_path = Path(f"{args.out_prefix}_buscorg_summary.json")
    json_path.write_text(json.dumps(summary_payload, indent=2), encoding="utf-8")

    # Escribir short_summary.txt estilo BUSCO
    txt_lines = [
        "# BUSCOrg (BUSCO de Organelas) v1.0.0 — Summary",
        f"# Lineage profile : {profile['lineage']} ({profile.get('organelle_type', 'mitochondrion')})",
        f"# PCG Completeness: {busco_pcg_str}",
        f"  {pcg_counts['S'] + pcg_counts['D']}\tComplete PCGs (C)",
        f"  {pcg_counts['S']}\tComplete and single-copy PCGs (S)",
        f"  {pcg_counts['D']}\tComplete and duplicated PCGs (D)",
        f"  {pcg_counts['F']}\tFragmented PCGs (F)",
        f"  {pcg_counts['M']}\tMissing PCGs (M)",
        f"  {n_pcgs}\tTotal PCGs searched",
    ]
    if rna_summary:
        txt_lines.extend([
            f"# RNA Completeness (Infernal CM): rRNAs={rna_summary['rrna_found']}/{rna_summary['rrna_expected']}, "
            f"tRNAs={rna_summary['trna_found']}/{rna_summary['trna_expected']}",
            f"# Full Organelle Score          : {rna_summary['total_genes_found']}/{rna_summary['total_genes_expected']} genes",
        ])
    rec6 = summary_payload["annotated_only_missing_recovered_by_6frame"]
    if rec6:
        txt_lines.append(f"# NOTE: PCGs recovered only via 6-frame translation (missed by annotator): {', '.join(rec6)}")

    txt_path = Path(f"{args.out_prefix}_buscorg_short_summary.txt")
    txt_path.write_text("\n".join(txt_lines) + "\n", encoding="utf-8")
    print(f"[BUSCOrg] {profile['lineage']} -> {busco_pcg_str}")


if __name__ == "__main__":
    main()
