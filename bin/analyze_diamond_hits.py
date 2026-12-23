#!/usr/bin/env python3
import sys
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import textwrap
from collections import defaultdict, Counter
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

# Lista canónica de genes codificantes de proteínas mitocondriales (PCGs)
PCG_ORDER = [
    'ATP6', 'ATP8',
    'COX1', 'COX2', 'COX3',
    'CYTB',
    'ND1', 'ND2', 'ND3', 'ND4', 'ND4L', 'ND5', 'ND6'
]

ALIAS_MAP = {
    'CO1': 'COX1', 'CO2': 'COX2', 'CO3': 'COX3',
    'COI': 'COX1', 'COII': 'COX2', 'COIII': 'COX3',
    'COB': 'CYTB',
    'AT6': 'ATP6', 'AT8': 'ATP8',
    'NAD1': 'ND1', 'NAD2': 'ND2', 'NAD3': 'ND3',
    'NAD4': 'ND4', 'NAD4L': 'ND4L', 'NAD5': 'ND5', 'NAD6': 'ND6'
}

def extract_pcg_gene(sseqid):
    """
    Extrae el gen de sseqid con formato 'GEN_genero_especie'.
    Normaliza sinónimos (COB->CYTB, NAD#->ND#) y filtra solo genes de proteínas.
    """
    raw_gen = sseqid.strip().split('_')[0].upper().replace('-', '')
    norm_gen = ALIAS_MAP.get(raw_gen, raw_gen)
    if norm_gen in PCG_ORDER:
        return norm_gen
    return None

def parse_diamond_outfmt6(hits_file):
    pidents = []
    read_pcgs = defaultdict(set)
    total_alignments = 0
    
    if not os.path.exists(hits_file) or os.path.getsize(hits_file) == 0:
        return pidents, read_pcgs, total_alignments
        
    with open(hits_file, 'r') as f:
        for line in f:
            sline = line.strip()
            if not sline or sline.startswith('#'):
                continue
            parts = sline.split('\t')
            if len(parts) < 5 or parts[0].lower() == 'qseqid':
                continue
            total_alignments += 1
            qseqid = parts[0]
            sseqid = parts[1]
            try:
                pident = float(parts[4])
                pidents.append(pident)
            except ValueError:
                pass
                
            gene = extract_pcg_gene(sseqid)
            if gene:
                read_pcgs[qseqid].add(gene)
                
    return pidents, read_pcgs, total_alignments

def _strings(lang):
    if lang == 'es':
        return {
            'no_hits': "Sin alineamientos DIAMOND disponibles",
            'bp_title': "Distribución de Identidad de Alineamientos (pident)",
            'sample': "Muestra",
            'ylabel_pident': "Porcentaje de Identidad (% pident)",
            'all_hits': "Todos los hits de DIAMOND\n(N = {n:,} alineamientos)",
            'metrics_hdr': "Métricas de pident:",
            'total_hits': "Total hits",
            'mean': "Media",
            'median': "Mediana",
            'minmax': "Mín - Máx",
            'no_pcgs': "Sin lecturas con genes mitocondriales identificados",
            'upset_title': "Intersección de Genes Mitocondriales por Lectura (UpSet Plot)",
            'n_reads': "N° de Lecturas",
            'total_pcg_reads': "Total lecturas PCGs",
            'multi_gene': "Multi-gen (>=2)",
            'full_mito': "Mitogenoma (>=10)",
            'single_gene': "Gen único (NUMTs)",
            'distinct_combos': "Comb. distintas",
            'breakdown': "Genes/Lectura:",
            'gene_s': "gen ",
            'gene_p': "gens",
            'total_reads_gene': "Total reads con gen",
            'combos_xlabel': "Combinaciones de genes ordenadas por frecuencia descendente (más abundantes → menos)",
        }
    return {
        'no_hits': "No DIAMOND alignments available",
        'bp_title': "Alignment Identity Distribution (pident)",
        'sample': "Sample",
        'ylabel_pident': "Percent Identity (% pident)",
        'all_hits': "All DIAMOND hits\n(N = {n:,} alignments)",
        'metrics_hdr': "pident Metrics:",
        'total_hits': "Total hits",
        'mean': "Mean",
        'median': "Median",
        'minmax': "Min - Max",
        'no_pcgs': "No reads with identified mitochondrial genes",
        'upset_title': "Mitochondrial Gene Intersection per Read (UpSet Plot)",
        'n_reads': "Number of Reads",
        'total_pcg_reads': "Total PCG reads",
        'multi_gene': "Multi-gene (>=2)",
        'full_mito': "Full-like (>=10)",
        'single_gene': "Single-gene (NUMTs)",
        'distinct_combos': "Distinct combos",
        'breakdown': "Genes/Read:",
        'gene_s': "gene ",
        'gene_p': "genes",
        'total_reads_gene': "Total reads w/ gene",
        'combos_xlabel': "Gene combinations sorted by descending frequency (most → least abundant)",
    }

def plot_pident_boxplot(pidents, out_prefix, sample_name, total_hits, lang='en'):
    S = _strings(lang)
    fig, ax = plt.subplots(figsize=(8.5, 6))
    
    if not pidents:
        ax.text(0.5, 0.5, S['no_hits'], ha='center', va='center', fontsize=12, color='gray')
        ax.axis('off')
    else:
        p_arr = np.array(pidents)
        q1 = np.percentile(p_arr, 25)
        median = np.median(p_arr)
        q3 = np.percentile(p_arr, 75)
        mean_val = np.mean(p_arr)
        
        bp = ax.boxplot(p_arr, patch_artist=True, widths=0.4,
                        boxprops=dict(facecolor='#63b3ed', color='#2b6cb0', linewidth=1.5),
                        medianprops=dict(color='#c53030', linewidth=2.0),
                        whiskerprops=dict(color='#2b6cb0', linewidth=1.5),
                        capprops=dict(color='#2b6cb0', linewidth=1.5),
                        flierprops=dict(marker='o', markerfacecolor='#e2e8f0', markeredgecolor='#a0aec0', markersize=3, alpha=0.5))
        
        wrapped_sample = textwrap.fill(sample_name, width=45)
        ax.set_title(f"{S['bp_title']}\n{S['sample']}: {wrapped_sample}",
                     fontsize=13, fontweight='bold', color='#1a365d')
        ax.set_ylabel(S['ylabel_pident'], fontsize=11, fontweight='bold')
        ax.set_xticks([1])
        ax.set_xticklabels([S['all_hits'].format(n=len(pidents))], fontsize=10)
        ax.grid(True, linestyle='--', alpha=0.5, axis='y')
        ax.set_ylim(max(0, np.min(p_arr) - 5), min(105, np.max(p_arr) + 5))
        
        info_text = (
            f"{S['metrics_hdr']}\n"
            f"  • {S['total_hits']}: {len(pidents):,}\n"
            f"  • {S['mean']}: {mean_val:.2f}%\n"
            f"  • {S['median']}: {median:.2f}%\n"
            f"  • Q1 - Q3: {q1:.2f}% - {q3:.2f}%\n"
            f"  • {S['minmax']}: {np.min(p_arr):.2f}% - {np.max(p_arr):.2f}%"
        )
        ax.text(0.98, 0.05, info_text, transform=ax.transAxes, fontsize=10,
                verticalalignment='bottom', horizontalalignment='right',
                bbox=dict(boxstyle='round,pad=0.5', facecolor='#f7fafc', edgecolor='#cbd5e0'))

    plt.tight_layout()
    plt.savefig(f"{out_prefix}_diamond_pident_boxplot.png", dpi=300)
    plt.savefig(f"{out_prefix}_diamond_pident_boxplot.pdf")
    plt.close()
    print(f"Boxplot guardado en: {out_prefix}_diamond_pident_boxplot.png/.pdf")

def plot_upset(read_pcgs, out_prefix, sample_name, max_combos=25, lang='en'):
    """
    Genera un UpSet Plot nativo en Matplotlib con panel de resumen acotado
    sin solapamiento respecto a las barras verticales u horizontales.
    """
    S = _strings(lang)
    combo_counts = Counter()
    gene_totals = Counter()
    reads_per_gene_count = Counter()
    
    for qseqid, genes in read_pcgs.items():
        if not genes:
            continue
        sorted_genes = tuple(sorted(list(genes), key=lambda g: PCG_ORDER.index(g) if g in PCG_ORDER else 99))
        combo_counts[sorted_genes] += 1
        reads_per_gene_count[len(genes)] += 1
        for g in genes:
            gene_totals[g] += 1
            
    fig = plt.figure(figsize=(14.5, 9.0))
    
    if not combo_counts:
        ax = fig.add_subplot(111)
        ax.text(0.5, 0.5, S['no_pcgs'], ha='center', va='center', fontsize=14, color='gray')
        ax.axis('off')
        plt.savefig(f"{out_prefix}_diamond_genes_upset.png", dpi=300)
        plt.savefig(f"{out_prefix}_diamond_genes_upset.pdf")
        plt.close()
        return combo_counts, reads_per_gene_count
        
    sorted_combos = sorted(combo_counts.keys(), key=lambda c: (-combo_counts[c], -len(c)))
    displayed_combos = sorted_combos[:max_combos]
    combo_values = [combo_counts[c] for c in displayed_combos]
    
    present_genes = [g for g in PCG_ORDER if any(g in c for c in displayed_combos)]
    if not present_genes:
        present_genes = sorted(list(set(g for c in displayed_combos for g in c)))
        
    n_combos = len(displayed_combos)
    n_genes = len(present_genes)
    
    gs = gridspec.GridSpec(2, 2, width_ratios=[2.4, 4.6], height_ratios=[3.3, 2.5], hspace=0.18, wspace=0.18,
                           top=0.87, bottom=0.10, left=0.04, right=0.97)
    
    wrapped_sample = textwrap.fill(sample_name, width=55)
    fig.text(0.5, 0.968, S['upset_title'], ha='center', va='top',
             fontsize=15, fontweight='bold', color='#1a365d')
    fig.text(0.5, 0.930, f"{S['sample']}: {wrapped_sample}", ha='center', va='top',
             fontsize=11.5, color='#4a5568')
    
    # ── 1. Panel Superior Derecho: Barras de intersección ──
    ax_top = fig.add_subplot(gs[0, 1])
    bars = ax_top.bar(range(n_combos), combo_values, color='#3182ce', edgecolor='black', linewidth=0.8, width=0.65)
    ax_top.set_ylabel(S['n_reads'], fontsize=11, fontweight='bold')
    ax_top.set_xlim(-0.5, n_combos - 0.5)
    ax_top.set_xticks([])
    ax_top.grid(True, linestyle='--', alpha=0.4, axis='y')
    
    max_v = max(combo_values) if combo_values else 1
    for bar in bars:
        h = bar.get_height()
        ax_top.text(bar.get_x() + bar.get_width() / 2.0, h + max_v * 0.015, f"{int(h):,}",
                    ha='center', va='bottom', fontsize=8, rotation=0 if n_combos <= 15 else 45)
    ax_top.set_ylim(0, max_v * 1.18)
    
    # ── 2. Panel Superior Izquierdo: Resumen acotado sin solapamiento ──
    ax_pie = fig.add_subplot(gs[0, 0])
    ax_pie.set_xlim(0, 1)
    ax_pie.set_ylim(0, 1)
    ax_pie.axis('off')
    
    total_reads_with_pcg = len(read_pcgs)
    reads_multi = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 2)
    pct_multi = (reads_multi / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
    reads_full = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 10)
    pct_full = (reads_full / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
    reads_single = reads_per_gene_count.get(1, 0)
    pct_single = (reads_single / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0

    summary_lines = [
        f"{S['total_pcg_reads']}: {total_reads_with_pcg:,}",
        f" • {S['multi_gene']}: {reads_multi:,} ({pct_multi:.1f}%)",
        f" • {S['full_mito']}: {reads_full:,} ({pct_full:.1f}%)",
        f" • {S['single_gene']}: {reads_single:,} ({pct_single:.1f}%)",
        f"{S['distinct_combos']}: {len(combo_counts):,}",
        f"{S['breakdown']}"
    ]
    for k in sorted(reads_per_gene_count.keys(), reverse=True):
        cnt = reads_per_gene_count[k]
        pct = (cnt / total_reads_with_pcg * 100) if total_reads_with_pcg > 0 else 0
        glbl = S['gene_p'] if k > 1 else S['gene_s']
        summary_lines.append(f" {k:2d} {glbl}: {cnt:,} ({pct:.1f}%)")
        
    box_fs = 8.0 if len(summary_lines) <= 15 else 7.0
    ax_pie.text(0.01, 0.98, "\n".join(summary_lines), transform=ax_pie.transAxes,
                fontsize=box_fs, verticalalignment='top', horizontalalignment='left',
                family='monospace', clip_on=True,
                bbox=dict(boxstyle='round,pad=0.38', facecolor='#edf2f7', edgecolor='#cbd5e0'))
    
    # ── 3. Panel Inferior Izquierdo: Barras horizontales de total por gen ──
    ax_left = fig.add_subplot(gs[1, 0])
    gene_counts_ordered = [gene_totals[g] for g in present_genes]
    y_pos = np.arange(n_genes)
    ax_left.barh(y_pos, gene_counts_ordered, color='#4a5568', edgecolor='black', height=0.6)
    ax_left.set_yticks(y_pos)
    ax_left.set_yticklabels(present_genes, fontsize=10, fontweight='bold')
    ax_left.invert_xaxis()
    ax_left.invert_yaxis()
    ax_left.set_xlabel(S['total_reads_gene'], fontsize=9, fontweight='bold')
    ax_left.grid(True, linestyle='--', alpha=0.4, axis='x')
    
    # ── 4. Panel Inferior Derecho: Matriz de puntos y conexiones ──
    ax_matrix = fig.add_subplot(gs[1, 1], sharex=ax_top)
    ax_matrix.set_xlim(-0.5, n_combos - 0.5)
    ax_matrix.set_ylim(n_genes - 0.5, -0.5)
    ax_matrix.set_yticks([])
    
    for i in range(n_genes):
        if i % 2 == 0:
            ax_matrix.axhspan(i - 0.5, i + 0.5, color='#f7fafc', zorder=0)
            
    for col_idx, combo in enumerate(displayed_combos):
        active_row_indices = [present_genes.index(g) for g in combo if g in present_genes]
        for r_idx in range(n_genes):
            ax_matrix.plot(col_idx, r_idx, marker='o', color='#e2e8f0', markersize=9, zorder=2)
        if len(active_row_indices) > 1:
            ax_matrix.plot([col_idx, col_idx], [min(active_row_indices), max(active_row_indices)],
                           color='#2b6cb0', linewidth=2.5, zorder=3)
        for r_idx in active_row_indices:
            ax_matrix.plot(col_idx, r_idx, marker='o', color='#2b6cb0', markersize=9, zorder=4)
            
    ax_matrix.grid(False)
    ax_matrix.set_xlabel(S['combos_xlabel'],
                         fontsize=10, fontweight='bold', labelpad=10)
    
    plt.savefig(f"{out_prefix}_diamond_genes_upset.png", dpi=300)
    plt.savefig(f"{out_prefix}_diamond_genes_upset.pdf")
    plt.close()
    print(f"UpSet Plot guardado en: {out_prefix}_diamond_genes_upset.png/.pdf")
    
    return combo_counts, reads_per_gene_count

def write_tsv_reports(pidents, combo_counts, reads_per_gene_count, out_tsv):
    with open(out_tsv, 'w') as out:
        out.write("# ========================================================\n")
        out.write("# Resumen de Hits DIAMOND y Genes por Lectura\n")
        out.write("# ========================================================\n\n")
        
        out.write("[SECCION 1: METRICAS DE IDENTIDAD (PIDENT)]\n")
        out.write("metric\tvalue\n")
        out.write(f"total_alignments\t{len(pidents)}\n")
        if pidents:
            p_arr = np.array(pidents)
            out.write(f"mean_pident\t{np.mean(p_arr):.2f}\n")
            out.write(f"median_pident\t{np.median(p_arr):.2f}\n")
            out.write(f"q1_pident\t{np.percentile(p_arr, 25):.2f}\n")
            out.write(f"q3_pident\t{np.percentile(p_arr, 75):.2f}\n")
            out.write(f"min_pident\t{np.min(p_arr):.2f}\n")
            out.write(f"max_pident\t{np.max(p_arr):.2f}\n")
        else:
            out.write("mean_pident\tNA\nmedian_pident\tNA\n")
            
        out.write("\n[SECCION 2: DISTRIBUCION DE CANTIDAD DE GENES POR LECTURA]\n")
        out.write("num_genes_in_read\tnum_reads\n")
        for k in sorted(reads_per_gene_count.keys(), reverse=True):
            out.write(f"{k}\t{reads_per_gene_count[k]}\n")
            
        out.write("\n[SECCION 2B: CLASIFICACION DE LECTURAS (GEN UNICO VS MULTI-GEN)]\n")
        out.write("category\tnum_reads\tpercentage\n")
        total_reads = sum(reads_per_gene_count.values())
        reads_multi = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 2)
        reads_single = reads_per_gene_count.get(1, 0)
        reads_full = sum(cnt for k, cnt in reads_per_gene_count.items() if k >= 10)
        out.write(f"total_reads_with_pcgs\t{total_reads}\t100.0%\n")
        out.write(f"multi_gene_reads_ge_2\t{reads_multi}\t{(reads_multi/total_reads*100 if total_reads else 0):.2f}%\n")
        out.write(f"complete_genome_reads_ge_10\t{reads_full}\t{(reads_full/total_reads*100 if total_reads else 0):.2f}%\n")
        out.write(f"single_gene_numts_eq_1\t{reads_single}\t{(reads_single/total_reads*100 if total_reads else 0):.2f}%\n")

        out.write("\n[SECCION 3: COMBINACIONES ESPECIFICAS DE GENES (ORDENADAS POR FRECUENCIA)]\n")
        out.write("gene_combination\tnum_genes\tnum_reads\n")
        sorted_combos = sorted(combo_counts.keys(), key=lambda c: (-combo_counts[c], -len(c)))
        for c in sorted_combos:
            out.write(f"{'+'.join(c)}\t{len(c)}\t{combo_counts[c]}\n")
            
    print(f"Reporte tabular guardado en: {out_tsv}")

def main():
    raw_args = sys.argv[1:]
    lang = 'en'
    pos_args = []
    i = 0
    while i < len(raw_args):
        if raw_args[i] == '--lang' and i + 1 < len(raw_args):
            lang = raw_args[i + 1].strip().lower()
            i += 2
        elif raw_args[i].startswith('--lang='):
            lang = raw_args[i].split('=', 1)[1].strip().lower()
            i += 1
        else:
            pos_args.append(raw_args[i])
            i += 1
    if lang not in ('en', 'es'):
        lang = 'en'
    if len(pos_args) < 3:
        sys.exit("Usage: analyze_diamond_hits.py <mt_hits.outfmt6.tsv> <output_prefix> <sample_name> [output_tsv] [--lang en|es]")
        
    hits_file = pos_args[0]
    out_prefix = pos_args[1]
    sample_name = pos_args[2]
    out_tsv = pos_args[3] if len(pos_args) > 3 else f"{out_prefix}_diamond_gene_counts.tsv"
    
    print(f"Analizando hits brutos de DIAMOND en: {hits_file}...")
    pidents, read_pcgs, total_hits = parse_diamond_outfmt6(hits_file)
    print(f"Total de alineamientos brutos: {total_hits:,}")
    print(f"Total de lecturas con genes PCG identificados: {len(read_pcgs):,}")
    
    plot_pident_boxplot(pidents, out_prefix, sample_name, total_hits, lang=lang)
    combo_counts, reads_per_gene_count = plot_upset(read_pcgs, out_prefix, sample_name, lang=lang)
    write_tsv_reports(pidents, combo_counts, reads_per_gene_count, out_tsv)

if __name__ == '__main__':
    main()
