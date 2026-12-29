#!/usr/bin/env python3
"""
bin/partial_fetch_and_validate.py
---------------------------------
Descarga parcial segura de lecturas largas (FASTQ/FASTA comprimidos en gzip o
sin comprimir) desde ENA mediante HTTP Range, con recorte limpio al último
registro completo, verificación estricta gzip -t y metadatos JSON.

Uso:
  python3 bin/partial_fetch_and_validate.py \
      --accession SRR26975046 \
      --max-bytes 1073741824 \
      --out-fastq SRR26975046.fq.gz \
      --out-meta partial_fetch_meta.json
"""

import argparse
import gzip
import json
import os
import subprocess
import sys
import urllib.error
import urllib.request
import zlib


USER_AGENT = "PULGA/1.3.0 (https://github.com/aabaricalla/PULGA)"


def query_ena_urls(accession: str, timeout: int = 30):
    """Consulta la API REST de ENA y devuelve lista de (https_url, total_bytes)."""
    url = (
        "https://www.ebi.ac.uk/ena/portal/api/filereport"
        f"?accession={accession}&result=read_run&fields=fastq_ftp,fastq_bytes&format=json"
    )
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))

    entries = []
    for row in (data or []):
        ftps = [u.strip() for u in (row.get("fastq_ftp") or "").split(";") if u.strip()]
        b_strs = [b.strip() for b in (row.get("fastq_bytes") or "").split(";") if b.strip()]
        for idx, u in enumerate(ftps):
            if u.startswith("ftp://"):
                https_u = "https://" + u[len("ftp://"):]
            elif u.startswith("http://") or u.startswith("https://"):
                https_u = u
            else:
                https_u = "https://" + u if u.startswith("ftp") else "https://ftp.sra.ebi.ac.uk/" + u
            total_b = int(b_strs[idx]) if idx < len(b_strs) and b_strs[idx].isdigit() else 0
            entries.append((https_u, total_b))
    return entries


def sanitize_truncated_stream_to_fastq_gz(
    raw_stream,
    out_fastq_gz: str,
    is_gzipped: bool = True,
    max_raw_bytes: int = 0,
):
    """
    Lee un flujo de bytes (posiblemente truncado a mitad de un bloque gzip o
    a mitad de un registro FASTQ/FASTA), extrae únicamente registros 100%
    íntegros y escribe un archivo .fq.gz válido.
    Devuelve (downloaded_bytes, valid_reads, valid_bases, fmt).
    """
    decomp = zlib.decompressobj(16 + zlib.MAX_WBITS) if is_gzipped else None
    text_buf = ""
    downloaded_bytes = 0
    valid_reads = 0
    valid_bases = 0
    detected_fmt = None

    # Buffers de estado para FASTQ (4 líneas) o FASTA (multilínea)
    fq_lines = []
    fa_header = None
    fa_seq_chunks = []

    def _emit_fastq_record(out_fh, lines_4):
        nonlocal valid_reads, valid_bases
        h, seq, plus, qual = lines_4
        if not h.startswith("@") or not plus.startswith("+"):
            return False
        if not seq or len(seq) != len(qual):
            return False
        out_fh.write(f"{h}\n{seq}\n+\n{qual}\n")
        valid_reads += 1
        valid_bases += len(seq)
        return True

    def _emit_fasta_as_fastq(out_fh, header, seq):
        nonlocal valid_reads, valid_bases
        if not header or not seq:
            return False
        rid = header[1:].strip()
        if not rid:
            return False
        qual = "I" * len(seq)
        out_fh.write(f"@{rid}\n{seq}\n+\n{qual}\n")
        valid_reads += 1
        valid_bases += len(seq)
        return True

    def _process_lines(out_fh, complete_lines):
        nonlocal detected_fmt, fq_lines, fa_header, fa_seq_chunks
        for raw_line in complete_lines:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if detected_fmt is None:
                if line.startswith("@"):
                    detected_fmt = "fastq"
                elif line.startswith(">"):
                    detected_fmt = "fasta"
                else:
                    continue

            if detected_fmt == "fastq":
                fq_lines.append(line)
                if len(fq_lines) == 4:
                    _emit_fastq_record(out_fh, fq_lines)
                    fq_lines = []
            else:
                if line.startswith(">"):
                    if fa_header is not None:
                        _emit_fasta_as_fastq(out_fh, fa_header, "".join(fa_seq_chunks))
                    fa_header = line
                    fa_seq_chunks = []
                else:
                    fa_seq_chunks.append(line)

    chunk_size = 256 * 1024
    with gzip.open(out_fastq_gz, "wt", encoding="utf-8", compresslevel=4) as out_fh:
        while True:
            to_read = chunk_size
            if max_raw_bytes > 0:
                remaining = max_raw_bytes - downloaded_bytes
                if remaining <= 0:
                    break
                to_read = min(chunk_size, remaining)

            raw_chunk = raw_stream.read(to_read)
            if not raw_chunk:
                break
            downloaded_bytes += len(raw_chunk)

            if is_gzipped:
                try:
                    buf = raw_chunk
                    chunks_out = []
                    while buf:
                        out_b = decomp.decompress(buf)
                        if out_b:
                            chunks_out.append(out_b)
                        if decomp.eof:
                            # Soporte para gzip concatenado / multi-miembro (p. ej. BGZF o cat *.fq.gz)
                            leftover = decomp.unused_data
                            if leftover:
                                decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                                buf = leftover
                            else:
                                # Preparar nuevo descompresor por si el siguiente raw_chunk trae otro miembro gzip
                                decomp = zlib.decompressobj(16 + zlib.MAX_WBITS)
                                buf = b""
                        else:
                            buf = b""
                    data_bytes = b"".join(chunks_out)
                except zlib.error:
                    # Truncamiento esperado o corrupción al final del corte HTTP Range
                    break
            else:
                data_bytes = raw_chunk

            if not data_bytes:
                continue

            text_buf += data_bytes.decode("utf-8", errors="ignore")
            if "\n" in text_buf:
                parts = text_buf.split("\n")
                text_buf = parts.pop()
                _process_lines(out_fh, parts)

        # Nota: en un corte parcial (truncado), NO emitimos el último registro FASTA
        # potencialmente incompleto ni líneas sueltas en text_buf; solo si el stream
        # terminó naturalmente (EOF real sin truncar por max_raw_bytes) emitimos el último FASTA.
        reached_natural_eof = (max_raw_bytes <= 0 or downloaded_bytes < max_raw_bytes)
        if reached_natural_eof:
            if text_buf:
                _process_lines(out_fh, [text_buf])
            if detected_fmt == "fasta" and fa_header is not None and fa_seq_chunks:
                _emit_fasta_as_fastq(out_fh, fa_header, "".join(fa_seq_chunks))

    return downloaded_bytes, valid_reads, valid_bases, (detected_fmt or "unknown")


def verify_gzip_integrity(path: str) -> bool:
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return False
    res = subprocess.run(["gzip", "-t", path], capture_output=True)
    return res.returncode == 0


def fetch_partial_from_url(url: str, max_bytes: int, out_fastq_gz: str, timeout: int = 60):
    """Descarga hasta max_bytes (0 = completo) vía HTTP Range y sanea a .fq.gz."""
    headers = {"User-Agent": USER_AGENT}
    if max_bytes > 0:
        headers["Range"] = f"bytes=0-{max_bytes - 1}"

    req = urllib.request.Request(url, headers=headers)
    is_gz = url.lower().endswith(".gz")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        http_status = getattr(resp, "status", 200)
        dl_bytes, valid_reads, valid_bases, fmt = sanitize_truncated_stream_to_fastq_gz(
            resp, out_fastq_gz, is_gzipped=is_gz, max_raw_bytes=max_bytes
        )
    return http_status, dl_bytes, valid_reads, valid_bases, fmt


def main():
    parser = argparse.ArgumentParser(
        description="Descarga parcial segura (HTTP Range) de FASTQ/FASTA.gz desde ENA con chequeo de integridad."
    )
    parser.add_argument("--accession", default="", help="Accesión SRA/ENA (ej. SRR26975046)")
    parser.add_argument("--url", default="", help="URL directa opcional (omite consulta API ENA)")
    parser.add_argument("--local-input", default="", help="Archivo local .fq.gz/.fa.gz (para pruebas o submuestreo local)")
    parser.add_argument("--max-bytes", type=int, default=1073741824, help="Máximo de bytes comprimidos a descargar (0 = completo)")
    parser.add_argument("--out-fastq", required=True, help="Archivo de salida .fq.gz saneado")
    parser.add_argument("--out-meta", required=True, help="Archivo JSON de metadatos de la descarga")
    parser.add_argument("--timeout", type=int, default=60, help="Timeout HTTP en segundos")
    args = parser.parse_args()

    meta = {
        "accession": args.accession,
        "source": "unknown",
        "requested_bytes": args.max_bytes,
        "downloaded_bytes": 0,
        "remote_total_bytes": 0,
        "is_complete_remote": False,
        "http_status": 0,
        "valid_reads": 0,
        "valid_bases": 0,
        "detected_format": "unknown",
        "gzip_ok": False,
    }

    if args.local_input:
        is_gz = args.local_input.lower().endswith(".gz")
        total_b = os.path.getsize(args.local_input)
        with open(args.local_input, "rb") as fh:
            dl_b, n_reads, n_bases, fmt = sanitize_truncated_stream_to_fastq_gz(
                fh, args.out_fastq, is_gzipped=is_gz, max_raw_bytes=args.max_bytes
            )
        meta.update({
            "source": "local",
            "downloaded_bytes": dl_b,
            "remote_total_bytes": total_b,
            "is_complete_remote": (args.max_bytes <= 0 or dl_b >= total_b),
            "http_status": 200,
            "valid_reads": n_reads,
            "valid_bases": n_bases,
            "detected_format": fmt,
        })
    else:
        target_url = args.url
        remote_total = 0
        ena_file_count = 1
        if not target_url:
            if not args.accession:
                sys.exit("[ERROR] Debe especificar --accession, --url o --local-input.")
            entries = query_ena_urls(args.accession, timeout=args.timeout)
            if not entries:
                meta["source"] = "ena_unavailable"
                with open(args.out_meta, "w", encoding="utf-8") as mf:
                    json.dump(meta, mf, indent=2)
                print(f"[INFO] ENA no posee FastQ directo para {args.accession}.", file=sys.stderr)
                sys.exit(2)
            ena_file_count = len(entries)
            # Usar el archivo más grande; si ENA expone múltiples FASTQ (>1), nunca marcar is_complete_remote=True
            entries.sort(key=lambda x: x[1], reverse=True)
            target_url, remote_total = entries[0]

        multi_file_ena = (ena_file_count > 1)
        effective_max = args.max_bytes
        if remote_total > 0 and args.max_bytes > 0 and args.max_bytes >= remote_total:
            effective_max = 0  # El archivo objetivo completo es menor al escalón solicitado

        http_status, dl_b, n_reads, n_bases, fmt = fetch_partial_from_url(
            target_url, effective_max, args.out_fastq, timeout=args.timeout
        )
        single_file_complete = (effective_max == 0 or (remote_total > 0 and dl_b >= remote_total))
        meta.update({
            "source": "ena_http_range" if effective_max > 0 else "ena_full",
            "url": target_url,
            "ena_file_count": ena_file_count,
            "multi_file_ena": multi_file_ena,
            "downloaded_bytes": dl_b,
            "remote_total_bytes": remote_total,
            "is_complete_remote": (single_file_complete and not multi_file_ena),
            "http_status": http_status,
            "valid_reads": n_reads,
            "valid_bases": n_bases,
            "detected_format": fmt,
        })

    gz_ok = verify_gzip_integrity(args.out_fastq)
    meta["gzip_ok"] = gz_ok
    with open(args.out_meta, "w", encoding="utf-8") as mf:
        json.dump(meta, mf, indent=2)

    print(
        f"[PARTIAL_FETCH] source={meta['source']} status={meta['http_status']} "
        f"bytes={meta['downloaded_bytes']} reads={meta['valid_reads']} "
        f"bases={meta['valid_bases']} gzip_ok={gz_ok}"
    )

    if not gz_ok or meta["valid_reads"] == 0:
        sys.exit("[ERROR] El archivo parcial generado falló la verificación gzip -t o contiene 0 lecturas válidas.")


if __name__ == "__main__":
    main()
