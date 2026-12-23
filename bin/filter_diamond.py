#!/usr/bin/env python3
import sys
import re

def merge_intervals(intervals):
    if not intervals:
        return 0
    intervals.sort()
    tot = 0
    cs, ce = intervals[0]
    for s, e in intervals[1:]:
        if s <= ce:
            if e > ce:
                ce = e
        else:
            tot += ce - cs + 1
            cs, ce = s, e
    return tot + (ce - cs + 1)


def main():
    if len(sys.argv) < 5:
        sys.exit(
            "Uso: filter_diamond.py <hits_tsv> <min_pident> <min_length> <output_tsv> "
            "[filter_iqr_outliers] [filter_numts] [numt_min_read_len] [numt_max_cov_frac]"
        )

    hits_file = sys.argv[1]
    min_pident = float(sys.argv[2])
    min_length = int(sys.argv[3])
    out_file = sys.argv[4]
    filter_iqr = False
    filter_numts = False
    numt_min_read_len = 15000
    numt_max_cov_frac = 0.20
    if len(sys.argv) > 5:
        filter_iqr = sys.argv[5].strip().lower() in ('true', '1', 'yes', '--filter-iqr-outliers')
    if len(sys.argv) > 6:
        filter_numts = sys.argv[6].strip().lower() in ('true', '1', 'yes', '--filter-numts')
    if len(sys.argv) > 7:
        numt_min_read_len = int(sys.argv[7])
    if len(sys.argv) > 8:
        numt_max_cov_frac = float(sys.argv[8])
    
    # Si el filtrado IQR está activo, realizar una pasada previa para determinar el bigote inferior de Tukey
    effective_min_pident = min_pident
    if filter_iqr:
        all_pidents = []
        with open(hits_file, 'r') as f:
            for line in f:
                sline = line.strip()
                if not sline or sline.startswith('#'):
                    continue
                parts = sline.split('\t')
                if len(parts) >= 5 and parts[0].lower() != 'qseqid':
                    try:
                        all_pidents.append(float(parts[4]))
                    except ValueError:
                        pass
        if len(all_pidents) >= 4:
            all_pidents.sort()
            n = len(all_pidents)
            q1 = all_pidents[int(n * 0.25)]
            q3 = all_pidents[int(n * 0.75)]
            iqr = q3 - q1
            iqr_cutoff = q1 - 1.5 * iqr
            effective_min_pident = max(min_pident, iqr_cutoff)
            print(f"[filter_diamond] Filtrado IQR de Outliers ACTIVO:\n"
                  f"  - Total alineamientos: {n:,}\n"
                  f"  - Q1: {q1:.2f}% | Q3: {q3:.2f}% | IQR: {iqr:.2f}%\n"
                  f"  - Límite inferior (Q1 - 1.5*IQR): {iqr_cutoff:.2f}%\n"
                  f"  - Umbral de identidad efectivo aplicado: {effective_min_pident:.2f}% (min_pident base: {min_pident:.2f}%)")
        else:
            print(f"[filter_diamond] Alineamientos insuficientes ({len(all_pidents)}) para calcular IQR. Usando min_pident={min_pident}%.")

    # Expresión regular para extraer el nombre del gen (compatible con GEN_especie_acc y prefijos_GEN_...)
    # Ejemplos: "COX1_Trichuris_trichiura_NC_017750.1" -> "COX1", "Drenale_ATP6_prot" -> "ATP6"
    gene_pattern = re.compile(r'(?:^|_)(ATP\d*|COX\d|CYTB|ND\d*L?|NAD\d*L?)', re.IGNORECASE)
    
    # Diccionario para almacenar el mejor hit por lectura: qseqid -> (bitscore, gen)
    best_hits = {}
    # Trazado de cobertura por lectura para filtro conservador de NUMTs (v1.3.0)
    read_cov = {}

    with open(hits_file, 'r') as f:
        for line in f:
            sline = line.strip()
            if not sline or sline.startswith('#'):
                continue
            parts = sline.split('\t')
            if len(parts) < 14 or parts[0].lower() == 'qseqid':
                continue

            qseqid = parts[0]
            sseqid = parts[1]
            try:
                qlen = int(parts[2])
                pident = float(parts[4])
                length = int(parts[5])
                qs = int(parts[8])
                qe = int(parts[9])
                bitscore = float(parts[13])
            except ValueError:
                continue

            # Aplicar filtros de calidad (con umbral efectivo, que incluye corte IQR si aplica)
            if pident >= effective_min_pident and length >= min_length:
                match = gene_pattern.search(sseqid)
                gen = match.group(1).upper() if match else sseqid.upper()

                if qseqid not in best_hits or bitscore > best_hits[qseqid][0]:
                    best_hits[qseqid] = (bitscore, gen)

                if filter_numts:
                    s, e = (qs, qe) if qs <= qe else (qe, qs)
                    rec = read_cov.get(qseqid)
                    if rec is None:
                        rec = [qlen, [(s, e)], {gen}]
                        read_cov[qseqid] = rec
                    else:
                        if qlen > rec[0]:
                            rec[0] = qlen
                        rec[1].append((s, e))
                        rec[2].add(gen)

    numt_dropped = 0
    with open(out_file, 'w') as out:
        for qseqid, (bitscore, gen) in best_hits.items():
            if filter_numts and qseqid in read_cov:
                qlen, ivs, genes = read_cov[qseqid]
                cov_frac = (merge_intervals(ivs) / qlen) if qlen > 0 else 1.0
                # Regla conservadora calibrada en v1.3: preserva minicírculos y mitogenomas gigantes (~47 kb)
                if qlen >= numt_min_read_len and cov_frac < numt_max_cov_frac and len(genes) == 1:
                    numt_dropped += 1
                    continue
            out.write(f"{qseqid}\t{gen}\n")

    if filter_numts:
        print(
            f"[filter_diamond] Filtro NUMT conservador ACTIVO "
            f"(qlen>={numt_min_read_len} bp, cov<{numt_max_cov_frac}, n_genes==1): "
            f"descartadas {numt_dropped} / {len(best_hits)} lecturas."
        )

if __name__ == '__main__':
    main()
