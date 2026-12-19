#!/usr/bin/env python3
"""
bin/update_diamond_db.py
------------------------
Actualización incremental de bases de datos DIAMOND (.dmnd) usando
`diamond makedb --append` (DIAMOND >= 2.2.9) con compuerta de calidad estricta
basada en BUSCOrg (`Complete` S/D, sin codones de stop internos), deduplicación
por secuencia (SHA-256) e ID, backup atómico, sincronización de archivos .faa
y registro persistente de auditoría (`diamond_append_registry.tsv`).

Uso:
  python3 bin/update_diamond_db.py \
      --buscorg-tsv results/clado_5/SampleX/buscorg/SampleX_buscorg_per_gene.tsv \
      --peptides results/clado_5/SampleX/rotated/SampleX_peptides.fasta \
      --sample-id SampleX \
      --species Caenorhabditis_elegans \
      --clade clado_5 \
      --db-dir resources/databases \
      --diamond-sif resources/singularity/diamond.sif \
      [--dry-run]
"""

import argparse
import datetime
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


REGISTRY_COLS = [
    "timestamp_utc",
    "sample_id",
    "species",
    "clade",
    "gene",
    "protein_id",
    "length_aa",
    "seq_sha256",
    "buscorg_status",
    "buscorg_evidence",
    "target_dbs",
    "diamond_version",
]


def seq_sha256(seq: str) -> str:
    norm = seq.upper().strip().rstrip("*")
    return hashlib.sha256(norm.encode("utf-8")).hexdigest()


def parse_fasta_dict(fasta_path: Path):
    records = {}
    if not fasta_path.exists():
        return records
    cur_id = None
    chunks = []
    with open(fasta_path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if cur_id is not None:
                    records[cur_id] = "".join(chunks)
                cur_id = s[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(s)
    if cur_id is not None:
        records[cur_id] = "".join(chunks)
    return records


def load_existing_hashes(faa_paths, registry_path: Path):
    seen_hashes = set()
    seen_ids = set()
    for p in faa_paths:
        if p.exists():
            for rid, seq in parse_fasta_dict(p).items():
                seen_ids.add(rid)
                seen_hashes.add(seq_sha256(seq))
    if registry_path.exists():
        with open(registry_path, "r", encoding="utf-8") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            sha_idx = header.index("seq_sha256") if "seq_sha256" in header else -1
            id_idx = header.index("protein_id") if "protein_id" in header else -1
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if sha_idx >= 0 and sha_idx < len(parts):
                    seen_hashes.add(parts[sha_idx])
                if id_idx >= 0 and id_idx < len(parts):
                    seen_ids.add(parts[id_idx])
    return seen_hashes, seen_ids


def filter_buscorg_complete(
    buscorg_tsv: Path,
    peptides_faa: Path,
    require_dual_evidence: bool = True,
    min_cov_pct: float = 80.0,
):
    """Filtra proteínas que pasan la compuerta de calidad estricta de BUSCOrg."""
    pep_map = parse_fasta_dict(peptides_faa)
    accepted = []
    rejected = []

    with open(buscorg_tsv, "r", encoding="utf-8") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {col: i for i, col in enumerate(header)}
        for line in fh:
            if not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            cat = parts[idx["category"]]
            if cat != "PCG":
                continue
            gene = parts[idx["gene"]]
            status = parts[idx["status"]]
            evidence = parts[idx["evidence"]]
            pid = parts[idx["protein_id"]]
            cov = float(parts[idx["coverage_pct"]])
            stops = int(parts[idx["internal_stops"]])

            if status not in {"S", "D"}:
                rejected.append((gene, pid, f"status={status}"))
                continue
            if stops > 0:
                rejected.append((gene, pid, f"internal_stops={stops}"))
                continue
            if cov < min_cov_pct:
                rejected.append((gene, pid, f"coverage={cov}%<{min_cov_pct}%"))
                continue
            if require_dual_evidence and evidence != "DIAMOND+HMM":
                rejected.append((gene, pid, f"evidence={evidence}!=DIAMOND+HMM"))
                continue
            if pid not in pep_map:
                rejected.append((gene, pid, "protein_id_not_in_peptides_fasta"))
                continue

            seq = pep_map[pid].upper().strip().rstrip("*")
            if "*" in seq or len(seq) < 30:
                rejected.append((gene, pid, "invalid_seq_or_internal_stop"))
                continue

            accepted.append({
                "gene": gene,
                "protein_id": pid,
                "seq": seq,
                "length_aa": len(seq),
                "seq_sha256": seq_sha256(seq),
                "status": status,
                "evidence": evidence,
            })

    return accepted, rejected


def build_diamond_cmd(diamond_sif: str, bind_dirs, diamond_args):
    if diamond_sif and os.path.exists(diamond_sif):
        runner = shutil.which("singularity") or shutil.which("apptainer")
        if not runner:
            raise RuntimeError("No se encontró singularity ni apptainer para ejecutar diamond.sif")
        cmd = [runner, "exec"]
        for b in sorted(set(str(Path(d).resolve()) for d in bind_dirs if d)):
            cmd.extend(["-B", b])
        cmd.extend([diamond_sif, "diamond"])
        cmd.extend(diamond_args)
        return cmd
    diamond_bin = shutil.which("diamond")
    if not diamond_bin:
        raise RuntimeError("No se encontró binario 'diamond' en PATH ni --diamond-sif válido.")
    return [diamond_bin] + diamond_args


def get_diamond_version(diamond_sif: str, bind_dirs) -> str:
    cmd = build_diamond_cmd(diamond_sif, bind_dirs, ["--version"])
    res = subprocess.run(cmd, capture_output=True, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Error consultando versión de DIAMOND: {res.stderr}")
    return res.stdout.strip().splitlines()[-1].strip()


def append_to_dmnd_atomic(dmnd_path: Path, faa_path: Path, new_records, diamond_sif: str, species: str, sample_id: str):
    """Realiza backup atómico, ejecuta diamond makedb --append, valida dbinfo y actualiza .faa."""
    dmnd_path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as td:
        tmp_in = Path(td) / "to_append.faa"
        with open(tmp_in, "w", encoding="utf-8") as fh:
            for r in new_records:
                new_header = f"{r['gene'].upper()}_{species}_{sample_id}_{r['protein_id']}"
                fh.write(f">{new_header}\n{r['seq']}\n")

        bak_path = dmnd_path.with_suffix(".dmnd.bak_append")
        existed = dmnd_path.exists()
        if existed:
            shutil.copy2(dmnd_path, bak_path)

        try:
            args = ["makedb", "--in", str(tmp_in), "-d", str(dmnd_path)]
            if existed:
                args.append("--append")
            cmd = build_diamond_cmd(diamond_sif, [dmnd_path.parent, td], args)
            res = subprocess.run(cmd, capture_output=True, text=True)
            if res.returncode != 0:
                raise RuntimeError(f"diamond makedb falló ({res.returncode}): {res.stderr}\n{res.stdout}")

            # Verificar integridad con diamond dbinfo
            vcmd = build_diamond_cmd(diamond_sif, [dmnd_path.parent], ["dbinfo", "-d", str(dmnd_path)])
            vres = subprocess.run(vcmd, capture_output=True, text=True)
            if vres.returncode != 0:
                raise RuntimeError(f"diamond dbinfo falló tras --append: {vres.stderr}")

            # Sincronizar archivo .faa fuente
            with open(faa_path, "a", encoding="utf-8") as out_faa:
                out_faa.write(tmp_in.read_text(encoding="utf-8"))

            if bak_path.exists():
                bak_path.unlink()
            return vres.stdout.strip()
        except Exception:
            if existed and bak_path.exists():
                shutil.move(str(bak_path), str(dmnd_path))
            raise


def append_registry(registry_path: Path, rows):
    write_header = not registry_path.exists() or registry_path.stat().st_size == 0
    with open(registry_path, "a", encoding="utf-8") as fh:
        if write_header:
            fh.write("\t".join(REGISTRY_COLS) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in REGISTRY_COLS) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Actualiza bases DIAMOND (.dmnd) vía makedb --append con compuerta BUSCOrg y registro de auditoría."
    )
    parser.add_argument("--buscorg-tsv", required=True, help="Archivo *_buscorg_per_gene.tsv")
    parser.add_argument("--peptides", required=True, help="Archivo *_peptides.fasta anotado")
    parser.add_argument("--sample-id", required=True, help="Identificador de muestra")
    parser.add_argument("--species", required=True, help="Nombre de especie (ej. Caenorhabditis_elegans)")
    parser.add_argument("--clade", required=True, help="Clado (ej. clado_5, clado_C)")
    parser.add_argument("--db-dir", default="resources/databases", help="Directorio de bases DIAMOND")
    parser.add_argument("--diamond-sif", default="resources/singularity/diamond.sif", help="Ruta a diamond.sif (>=2.2.9)")
    parser.add_argument("--allow-single-evidence", action="store_true", help="Permite proteínas con evidencia solo DIAMOND o solo HMM (por defecto exige DIAMOND+HMM)")
    parser.add_argument("--min-cov-pct", type=float, default=80.0, help="Cobertura mínima (%) para aceptar proteína")
    parser.add_argument("--dry-run", action="store_true", help="Audita qué proteínas se agregarían sin modificar .dmnd ni registro")
    args = parser.parse_args()

    db_dir = Path(args.db_dir)
    registry_path = db_dir / "diamond_append_registry.tsv"
    clade_clean = args.clade.strip()
    clade_dmnd = db_dir / f"{clade_clean}_pcgs.dmnd"
    clade_faa = db_dir / f"{clade_clean}_pcgs.faa"
    pan_dmnd = db_dir / "nematoda_all_clades_pcgs.dmnd"
    pan_faa = db_dir / "nematoda_all_clades_pcgs.faa"

    accepted, rejected = filter_buscorg_complete(
        Path(args.buscorg_tsv),
        Path(args.peptides),
        require_dual_evidence=not args.allow_single_evidence,
        min_cov_pct=args.min_cov_pct,
    )

    seen_hashes, seen_ids = load_existing_hashes([clade_faa, pan_faa], registry_path)
    novel = []
    skipped_dup = 0
    for rec in accepted:
        if rec["seq_sha256"] in seen_hashes or rec["protein_id"] in seen_ids:
            skipped_dup += 1
            continue
        seen_hashes.add(rec["seq_sha256"])
        seen_ids.add(rec["protein_id"])
        novel.append(rec)

    print(
        f"[UPDATE_DIAMOND] Muestra={args.sample_id} | Candidatas BUSCOrg={len(accepted)} | "
        f"Rechazadas={len(rejected)} | Duplicadas={skipped_dup} | Nuevas a agregar={len(novel)}"
    )
    for g, pid, reason in rejected:
        print(f"  [SKIP] {g} ({pid}): {reason}")

    if not novel:
        print("[UPDATE_DIAMOND] No hay proteínas nuevas elegibles para --append.")
        return

    if args.dry_run:
        for r in novel:
            print(f"  [DRY-RUN ADD] {r['gene']} | {r['protein_id']} | {r['length_aa']} aa | {r['status']} ({r['evidence']}) | sha256={r['seq_sha256'][:12]}")
        return

    dver = get_diamond_version(args.diamond_sif, [db_dir])
    targets = [(clade_dmnd, clade_faa), (pan_dmnd, pan_faa)]
    target_names = [p.name for p, _ in targets]

    for dmnd_p, faa_p in targets:
        print(f"[APPEND] Actualizando {dmnd_p.name} (+{len(novel)} proteínas) con {dver}...")
        append_to_dmnd_atomic(dmnd_p, faa_p, novel, args.diamond_sif, args.species, args.sample_id)

    ts = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    reg_rows = []
    for r in novel:
        reg_rows.append({
            "timestamp_utc": ts,
            "sample_id": args.sample_id,
            "species": args.species,
            "clade": clade_clean,
            "gene": r["gene"],
            "protein_id": r["protein_id"],
            "length_aa": r["length_aa"],
            "seq_sha256": r["seq_sha256"],
            "buscorg_status": r["status"],
            "buscorg_evidence": r["evidence"],
            "target_dbs": ",".join(target_names),
            "diamond_version": dver,
        })
    append_registry(registry_path, reg_rows)
    print(f"[OK] {len(novel)} proteínas registradas en {registry_path}")


if __name__ == "__main__":
    main()
