#!/usr/bin/env python3
"""
bin/build_buscorg_hmms.py
-------------------------
Construye modelos HMM propios de BUSCOrg (HMMER 3.4 hmmbuild) y calibra los
perfiles de linaje JSON (nematoda_mt_12.json y metazoa_mt_13.json) a partir de
las secuencias proteicas de referencia (resources/databases/*.faa y/o
resources/mitos_db/Metazoa_RefSeq235/featureProt/*.fas).

Ejecución dentro de mitos.sif (incluye Biopython + HMMER 3.4 hmmbuild):
  singularity exec -B . resources/singularity/mitos.sif \
      python3 bin/build_buscorg_hmms.py \
      --nematoda-faa resources/databases/nematoda_all_clades_pcgs.faa \
      --refseq-dir resources/mitos_db/Metazoa_RefSeq235/featureProt \
      --outdir resources/buscorg_profiles
"""

import argparse
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices


PCGS_13 = [
    "atp6", "atp8", "cob", "cox1", "cox2", "cox3",
    "nad1", "nad2", "nad3", "nad4", "nad4l", "nad5", "nad6",
]
PCGS_12 = [g for g in PCGS_13 if g != "atp8"]

RRNAS_2 = ["rrnS", "rrnL"]
TRNAS_22 = [
    "trnA", "trnC", "trnD", "trnE", "trnF", "trnG", "trnH", "trnI",
    "trnK", "trnL1", "trnL2", "trnM", "trnN", "trnP", "trnQ", "trnR",
    "trnS1", "trnS2", "trnT", "trnV", "trnW", "trnY",
]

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


def normalize_gene(header: str) -> str:
    head = header.strip().split()[0]
    for tok in head.replace("|", "_").replace("-", "_").split("_"):
        u = tok.upper()
        if u in GENE_ALIASES:
            return GENE_ALIASES[u]
    return ""


def clean_aa(seq_str: str) -> str:
    valid = set("ACDEFGHIKLMNPQRSTVWY")
    s = seq_str.upper().rstrip("*")
    if "*" in s:
        return ""
    return "".join(c if c in valid else "X" for c in s)


def load_sequences_by_gene(nematoda_faa: Path, refseq_dir: Path):
    nem_seqs = defaultdict(list)
    if nematoda_faa and nematoda_faa.exists():
        for rec in SeqIO.parse(str(nematoda_faa), "fasta"):
            g = normalize_gene(rec.id)
            if not g:
                continue
            s = clean_aa(str(rec.seq))
            if len(s) >= 35:
                nem_seqs[g].append((rec.id, s))

    ref_seqs = defaultdict(list)
    if refseq_dir and refseq_dir.is_dir():
        for g in PCGS_13:
            fpath = refseq_dir / f"{g}.fas"
            if not fpath.exists():
                continue
            for rec in SeqIO.parse(str(fpath), "fasta"):
                s = clean_aa(str(rec.seq))
                if len(s) >= 35:
                    ref_seqs[g].append((rec.id, s))
    return nem_seqs, ref_seqs


def select_representative(seqs, max_n=24):
    """Selecciona hasta max_n secuencias representativas diversas en torno a la mediana de longitud."""
    if not seqs:
        return []
    lens = [len(s) for _, s in seqs]
    med = statistics.median(lens)
    # Filtrar a secuencias completas dentro de [0.85*med, 1.15*med]
    filtered = [(rid, s) for rid, s in seqs if 0.85 * med <= len(s) <= 1.15 * med]
    if len(filtered) < 3:
        filtered = list(seqs)

    # Deduplicar secuencias idénticas
    seen = set()
    uniq = []
    for rid, s in filtered:
        if s not in seen:
            seen.add(s)
            uniq.append((rid, s))

    if len(uniq) <= max_n:
        return uniq

    # Submuestreo uniforme a lo largo de la lista (preservando diversidad taxonómica)
    step = len(uniq) / max_n
    return [uniq[int(i * step)] for i in range(max_n)]


def star_align_sequences(rep_seqs):
    """Alineamiento múltiple rápido estilo estrella (o MAFFT si existe en PATH)."""
    if len(rep_seqs) == 1:
        return rep_seqs

    mafft_bin = shutil.which("mafft")
    if mafft_bin:
        with tempfile.TemporaryDirectory() as td:
            in_fa = Path(td) / "in.faa"
            with open(in_fa, "w", encoding="utf-8") as fh:
                for rid, s in rep_seqs:
                    fh.write(f">{rid}\n{s}\n")
            res = subprocess.run([mafft_bin, "--auto", "--quiet", str(in_fa)], capture_output=True, text=True)
            if res.returncode == 0 and res.stdout.strip():
                aligned = []
                cur_id, cur_s = None, []
                for line in res.stdout.splitlines():
                    if line.startswith(">"):
                        if cur_id is not None:
                            aligned.append((cur_id, "".join(cur_s)))
                        cur_id = line[1:].strip().split()[0]
                        cur_s = []
                    else:
                        cur_s.append(line.strip())
                if cur_id is not None:
                    aligned.append((cur_id, "".join(cur_s)))
                if aligned:
                    return aligned

    # Fallback determinista: alineamiento en estrella contra el centroide de longitud mediana
    med_len = statistics.median(len(s) for _, s in rep_seqs)
    center_idx = min(range(len(rep_seqs)), key=lambda i: abs(len(rep_seqs[i][1]) - med_len))
    center_id, center_seq = rep_seqs[center_idx]

    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -1.0

    # Proyectar cada secuencia sobre las columnas del centroide (ignorando inserciones raras)
    L = len(center_seq)
    aligned = [(center_id, center_seq)]
    for idx, (rid, seq) in enumerate(rep_seqs):
        if idx == center_idx:
            continue
        aln = aligner.align(center_seq, seq)[0]
        # Mapear posición i del centroide -> carácter en seq (o '-')
        row = ["-"] * L
        blocks_c, blocks_q = aln.aligned
        for (c0, c1), (q0, q1) in zip(blocks_c, blocks_q):
            for offset in range(min(c1 - c0, q1 - q0)):
                row[c0 + offset] = seq[q0 + offset]
        aligned.append((rid, "".join(row)))
    return aligned


def build_hmm(gene: str, aligned_seqs, out_hmm: Path):
    with tempfile.TemporaryDirectory() as td:
        aln_path = Path(td) / f"{gene}.afa"
        with open(aln_path, "w", encoding="utf-8") as fh:
            for idx, (rid, seq) in enumerate(aligned_seqs, 1):
                fh.write(f">{gene}_{idx}_{rid[:24]}\n{seq}\n")
        cmd = ["hmmbuild", "--amino", "-n", gene, str(out_hmm), str(aln_path)]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"hmmbuild falló para {gene}: {res.stderr}")


def compute_gene_stats(seqs):
    if not seqs:
        return {"mean_len": 150, "median_len": 150, "std_len": 30, "n_ref": 0}
    lens = [len(s) for _, s in seqs]
    return {
        "mean_len": round(statistics.mean(lens), 1),
        "median_len": int(statistics.median(lens)),
        "std_len": round(statistics.stdev(lens), 1) if len(lens) > 1 else 0.0,
        "n_ref": len(lens),
    }


def main():
    parser = argparse.ArgumentParser(description="Construye HMMs y perfiles JSON para BUSCOrg.")
    parser.add_argument("--nematoda-faa", default="resources/databases/nematoda_all_clades_pcgs.faa")
    parser.add_argument("--refseq-dir", default="resources/mitos_db/Metazoa_RefSeq235/featureProt")
    parser.add_argument("--outdir", default="resources/buscorg_profiles")
    parser.add_argument("--max-seqs-per-hmm", type=int, default=20)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    hmm_dir = outdir / "hmms"
    hmm_dir.mkdir(parents=True, exist_ok=True)

    nem_seqs, ref_seqs = load_sequences_by_gene(Path(args.nematoda_faa), Path(args.refseq_dir))

    nem_profile_genes = {}
    met_profile_genes = {}

    for gene in PCGS_13:
        # Combinar nematoda (prioridad) + metazoa RefSeq para que el HMM generalice a ambos
        pool_nem = select_representative(nem_seqs.get(gene, []), max_n=args.max_seqs_per_hmm)
        pool_ref = select_representative(ref_seqs.get(gene, []), max_n=args.max_seqs_per_hmm)
        combined = []
        seen = set()
        for rid, s in (pool_nem[:12] + pool_ref[:12]):
            if s not in seen:
                seen.add(s)
                combined.append((rid, s))
        if not combined:
            print(f"[WARN] Sin secuencias para {gene}, omitiendo HMM.", file=sys.stderr)
            continue

        aligned = star_align_sequences(combined)
        hmm_path = hmm_dir / f"{gene}.hmm"
        build_hmm(gene, aligned, hmm_path)
        print(f"[OK] HMM generado: {hmm_path.name} ({len(aligned)} secuencias, len={len(aligned[0][1])} aa)")

        met_stats = compute_gene_stats(ref_seqs.get(gene) or nem_seqs.get(gene))
        met_stats["hmm"] = f"hmms/{gene}.hmm"
        met_profile_genes[gene] = met_stats

        if gene in PCGS_12:
            nem_stats = compute_gene_stats(nem_seqs.get(gene) or ref_seqs.get(gene))
            nem_stats["hmm"] = f"hmms/{gene}.hmm"
            nem_profile_genes[gene] = nem_stats

    # Concatenar todos los HMM en un único archivo all_pcgs.hmm para búsquedas rápidas
    all_hmm = hmm_dir / "all_pcgs.hmm"
    with open(all_hmm, "w", encoding="utf-8") as out_f:
        for gene in PCGS_13:
            p = hmm_dir / f"{gene}.hmm"
            if p.exists():
                out_f.write(p.read_text(encoding="utf-8"))
    print(f"[OK] Banco HMM consolidado: {all_hmm}")

    # Escribir perfiles JSON extensibles (preparados para futuros perfiles de cloroplastos/plástidos)
    profiles = {
        "nematoda_mt_12.json": {
            "lineage": "nematoda_mt_12",
            "organelle_type": "mitochondrion",
            "description": "Nematoda mitochondrial core profile (12 PCGs without atp8 + 2 rRNAs + 22 tRNAs)",
            "default_genetic_code": 5,
            "min_complete_cov": 0.80,
            "min_fragment_cov": 0.20,
            "max_evalue": 1e-3,
            "pcgs": nem_profile_genes,
            "rrnas": RRNAS_2,
            "trnas": TRNAS_22,
        },
        "metazoa_mt_13.json": {
            "lineage": "metazoa_mt_13",
            "organelle_type": "mitochondrion",
            "description": "Metazoa canonical mitochondrial profile (13 PCGs including atp8 + 2 rRNAs + 22 tRNAs)",
            "default_genetic_code": 5,
            "min_complete_cov": 0.80,
            "min_fragment_cov": 0.20,
            "max_evalue": 1e-3,
            "pcgs": met_profile_genes,
            "rrnas": RRNAS_2,
            "trnas": TRNAS_22,
        },
    }

    for fname, payload in profiles.items():
        out_json = outdir / fname
        out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
        print(f"[OK] Perfil BUSCOrg escrito: {out_json} ({len(payload['pcgs'])} PCGs)")


if __name__ == "__main__":
    main()
