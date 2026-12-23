#!/usr/bin/env python3
import sys
import gzip
import os
import subprocess
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import random
import textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.gridspec as gridspec

def open_fast_stream(file_path):
    """
    Abre una tubería de descompresión optimizada en C (gzip -dc) con búfer de 1MB
    para paralelizar la E/S fuera del GIL de Python. En caso de error, recurre a gzip.open.
    """
    if file_path.endswith('.gz'):
        try:
            p = subprocess.Popen(['gzip', '-dc', file_path], stdout=subprocess.PIPE, bufsize=1048576)
            return p.stdout, p
        except Exception:
            return gzip.open(file_path, 'rb'), None
    return open(file_path, 'rb', buffering=1048576), None

def detect_format(file_path):
    """
    Doble chequeo del formato: por extensión (.fastq, .fq vs .fasta, .fa)
    y por el primer carácter no vacío ('@' vs '>').
    """
    name = file_path.lower()
    if name.endswith('.gz'):
        name = name[:-3]
    ext_format = None
    if name.endswith(('.fastq', '.fq')):
        ext_format = 'fastq'
    elif name.endswith(('.fasta', '.fa', '.fna', '.fas')):
        ext_format = 'fasta'
        
    content_format = None
    f, proc = open_fast_stream(file_path)
    try:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(b'@'):
                content_format = 'fastq'
            elif line.startswith(b'>'):
                content_format = 'fasta'
            break
    except Exception as e:
        print(f"Advertencia al inspeccionar cabecera de {file_path}: {e}", file=sys.stderr)
    finally:
        f.close()
        if proc:
            proc.wait()
        
    if content_format:
        return content_format
    if ext_format:
        return ext_format
    return 'fastq'

def get_fastq_data(file_path):
    lengths = []
    qualities = []
    total_bases = 0
    
    f, proc = open_fast_stream(file_path)
    try:
        while True:
            header = f.readline()
            if not header:
                break
            seq = f.readline().strip()
            f.readline()  # +
            qual = f.readline().strip()
            
            L = len(seq)
            if L == 0:
                continue
                
            # qual es bytes en Python 3; usar len(qual) para evitar sesgo si qual está truncado
            q_avg = ((sum(qual) / len(qual)) - 33.0) if qual else 0.0
            lengths.append(L)
            qualities.append(q_avg)
            total_bases += L
    except Exception as e:
        print(f"Error leyendo FASTQ ({file_path}): {e}", file=sys.stderr)
        return None
    finally:
        f.close()
        if proc:
            rc = proc.wait()
            if rc != 0:
                print(f"ERROR: descompresión gzip falló (código {rc}) en {file_path}", file=sys.stderr)
                return None
        
    if not lengths:
        return None
    return np.array(lengths, dtype=np.int64), np.array(qualities, dtype=np.float32), total_bases

def get_fasta_data(file_path):
    lengths = []
    total_bases = 0
    
    f, proc = open_fast_stream(file_path)
    try:
        curr_len = 0
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(b'>'):
                if curr_len > 0:
                    lengths.append(curr_len)
                    total_bases += curr_len
                    curr_len = 0
            else:
                curr_len += len(line)
        if curr_len > 0:
            lengths.append(curr_len)
            total_bases += curr_len
    except Exception as e:
        print(f"Error leyendo FASTA ({file_path}): {e}", file=sys.stderr)
        return None
    finally:
        f.close()
        if proc:
            rc = proc.wait()
            if rc != 0:
                print(f"ERROR: descompresión gzip falló (código {rc}) en {file_path}", file=sys.stderr)
                return None
        
    if not lengths:
        return None
    return np.array(lengths, dtype=np.int64), None, total_bases

def calculate_n50(lengths, total_bases):
    sorted_len = np.sort(lengths)[::-1]
    cum_sum = np.cumsum(sorted_len)
    half_bases = total_bases / 2.0
    n50_idx = np.where(cum_sum >= half_bases)[0][0]
    return sorted_len[n50_idx]

def representative_subsample(lengths, qualities, max_points=20000):
    """
    Submuestreo representativo garantizando:
    1. Incluir SIEMPRE la lectura más larga y el top de lecturas más largas.
    2. Submuestreo estratificado por longitud (log scale) para no sobrerepresentar
       las lecturas cortas y preservar las raras lecturas largas.
    """
    n = len(lengths)
    if n <= max_points:
        return np.arange(n)
        
    selected_indices = set()
    
    # 1. Siempre incluir los top lecturas más largas (hasta 5% de la cuota o top 1000)
    top_k = min(1000, max(50, int(max_points * 0.05)))
    longest_indices = np.argsort(lengths)[-top_k:]
    for idx in longest_indices:
        selected_indices.add(int(idx))
        
    # 2. Muestreo estratificado en bins logarítmicos de longitud
    remaining_quota = max_points - len(selected_indices)
    log_lens = np.log10(np.maximum(lengths, 1))
    bins = np.linspace(np.min(log_lens), np.max(log_lens), 30)
    bin_indices = np.digitize(log_lens, bins)
    
    per_bin_quota = max(10, remaining_quota // len(bins))
    rng = np.random.default_rng(42)
    
    for b in range(1, len(bins) + 1):
        in_bin = np.where(bin_indices == b)[0]
        if len(in_bin) == 0:
            continue
        if len(in_bin) <= per_bin_quota:
            for idx in in_bin:
                selected_indices.add(int(idx))
        else:
            sample = rng.choice(in_bin, size=per_bin_quota, replace=False)
            for idx in sample:
                selected_indices.add(int(idx))
                
    # 3. Completar aleatoriamente con máscara booleana NumPy (evita OOM en WGS)
    if len(selected_indices) < max_points:
        needed = max_points - len(selected_indices)
        mask = np.ones(n, dtype=bool)
        if selected_indices:
            mask[np.fromiter(selected_indices, dtype=np.int64)] = False
        remaining_idx = np.flatnonzero(mask)
        if len(remaining_idx) > 0:
            extra = rng.choice(remaining_idx, size=min(needed, len(remaining_idx)), replace=False)
            for idx in extra:
                selected_indices.add(int(idx))
                
    return np.array(sorted(list(selected_indices)))

def set_bicolor_title(fig, title_main, sample_name, y_top=0.968, max_title_width=52, max_sample_width=50, lang='en'):
    """
    Jerarquía visual multi-línea con ajuste automático para evitar desbordes horizontales.
    Línea(s) superior(es) en negrita (14.5 pt) para el tipo de gráfico.
    Línea(s) inferior(es) en 11 pt (#4a5568) para la muestra (envuelta a 2-3 líneas si es larga).
    """
    sample_prefix = "Muestra" if lang == 'es' else "Sample"
    wrapped_title = textwrap.fill(title_main, width=max_title_width)
    wrapped_sample = textwrap.fill(f"{sample_prefix}: {sample_name}", width=max_sample_width)
    n_title_lines = wrapped_title.count('\n') + 1
    n_sample_lines = wrapped_sample.count('\n') + 1

    fig.text(0.5, y_top, wrapped_title, ha='center', va='top', fontsize=14.5, fontweight='bold', color='#1a365d')
    y_sample = y_top - (0.032 * n_title_lines) - 0.008
    fig.text(0.5, y_sample, wrapped_sample, ha='center', va='top', fontsize=11, color='#4a5568')
    return max(0.76, y_sample - (0.028 * n_sample_lines) - 0.025)

def generate_pdf(input_path, out_pdf, sample_name, out_tsv=None, lang='en'):
    is_es = (lang == 'es')
    fmt = detect_format(input_path)
    print(f"Analizando {input_path} (formato detectado: {fmt.upper()})...")
    
    if fmt == 'fasta':
        data = get_fasta_data(input_path)
    else:
        data = get_fastq_data(input_path)
        
    if data is None:
        with PdfPages(out_pdf) as pdf:
            fig, ax = plt.subplots(figsize=(8.5, 11))
            ax.axis('off')
            err_msg = (
                f"No se pudieron extraer datos de:\n{os.path.basename(input_path)}\n\nEl archivo podría estar vacío o dañado."
                if is_es else
                f"Could not extract read data from:\n{os.path.basename(input_path)}\n\nThe file may be empty or corrupted."
            )
            ax.text(0.5, 0.5, err_msg, ha='center', va='center', fontsize=14, color='red')
            pdf.savefig()
            plt.close()
        if out_tsv:
            with open(out_tsv, 'w') as out:
                out.write("metric\tvalue\n")
                out.write("format\t" + fmt + "\n")
                out.write("total_reads\t0\n")
        return

    lengths, qualities, total_bases = data
    num_reads = len(lengths)
    
    mean_len = float(np.mean(lengths))
    median_len = float(np.median(lengths))
    n50 = int(calculate_n50(lengths, total_bases))
    max_len = int(np.max(lengths))
    min_len = int(np.min(lengths))
    
    if fmt == 'fastq' and qualities is not None:
        mean_qual = float(np.mean(qualities))
        median_qual = float(np.median(qualities))
    else:
        mean_qual = None
        median_qual = None

    # Guardar TSV
    if out_tsv:
        with open(out_tsv, 'w') as out:
            out.write("metric\tvalue\n")
            out.write(f"format\t{fmt}\n")
            out.write(f"total_reads\t{num_reads}\n")
            out.write(f"total_bases\t{total_bases}\n")
            out.write(f"mean_read_length\t{mean_len:.1f}\n")
            out.write(f"median_read_length\t{median_len:.1f}\n")
            out.write(f"n50_read_length\t{n50}\n")
            out.write(f"max_read_length\t{max_len}\n")
            out.write(f"min_read_length\t{min_len}\n")
            mean_q_str = f"{mean_qual:.2f}" if mean_qual is not None else "NA"
            median_q_str = f"{median_qual:.2f}" if median_qual is not None else "NA"
            out.write(f"mean_read_quality\t{mean_q_str}\n")
            out.write(f"median_read_quality\t{median_q_str}\n")
        print(f"Reporte TSV guardado en: {out_tsv}")

    with PdfPages(out_pdf) as pdf:
        
        # ── PÁGINA 1: Resumen de Métricas ──
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis('off')
        
        p1_title = f"Reporte de Estadísticas de Lecturas ({fmt.upper()})" if is_es else f"Read Statistics Report ({fmt.upper()})"
        set_bicolor_title(fig, p1_title, sample_name, y_top=0.955, max_title_width=48, max_sample_width=48, lang=lang)
        
        if is_es:
            table_data = [
                ["Formato de Archivo", fmt.upper()],
                ["Total de Lecturas", f"{num_reads:,}"],
                ["Total de Bases", f"{total_bases:,} bp"],
                ["N50 de Lecturas", f"{n50:,} bp"],
                ["Longitud de Lectura", ""],
                ["  - Promedio (Mean)", f"{mean_len:,.1f} bp"],
                ["  - Mediana (Median)", f"{median_len:,.1f} bp"],
                ["  - Máxima (Max)", f"{max_len:,} bp"],
                ["  - Mínima (Min)", f"{min_len:,} bp"]
            ]
            if fmt == 'fastq' and mean_qual is not None:
                table_data.extend([
                    ["Calidad de Base (Phred)", ""],
                    ["  - Promedio (Mean)", f"{mean_qual:.2f}"],
                    ["  - Mediana (Median)", f"{median_qual:.2f}"]
                ])
            else:
                table_data.append(["Calidad de Base (Phred)", "No aplicable (FASTA sin calidad)"])
            footer_txt = f"Generado automáticamente por PULGA\nArchivo: {os.path.basename(input_path)}"
        else:
            table_data = [
                ["File Format", fmt.upper()],
                ["Total Reads", f"{num_reads:,}"],
                ["Total Bases", f"{total_bases:,} bp"],
                ["Read N50", f"{n50:,} bp"],
                ["Read Length", ""],
                ["  - Mean", f"{mean_len:,.1f} bp"],
                ["  - Median", f"{median_len:,.1f} bp"],
                ["  - Maximum", f"{max_len:,} bp"],
                ["  - Minimum", f"{min_len:,} bp"]
            ]
            if fmt == 'fastq' and mean_qual is not None:
                table_data.extend([
                    ["Base Quality (Phred)", ""],
                    ["  - Mean", f"{mean_qual:.2f}"],
                    ["  - Median", f"{median_qual:.2f}"]
                ])
            else:
                table_data.append(["Base Quality (Phred)", "Not applicable (FASTA without qualities)"])
            footer_txt = f"Automatically generated by PULGA\nFile: {os.path.basename(input_path)}"
            
        col_widths = [0.54, 0.44]
        table = ax.table(cellText=table_data, colWidths=col_widths, loc='center', cellLoc='left')
        table.auto_set_font_size(False)
        table.set_fontsize(10.5)
        table.scale(1.0, 1.75)
        
        for i, row in enumerate(table_data):
            cell_left = table[(i, 0)]
            cell_right = table[(i, 1)]
            if row[1] == "":
                cell_left.set_text_props(weight='bold', color='white')
                cell_left.set_facecolor('#2b6cb0')
                cell_right.set_facecolor('#2b6cb0')
            else:
                cell_left.set_facecolor('#f7fafc')
                cell_right.set_facecolor('#edf2f7')
                
        ax.text(0.5, 0.05, footer_txt, ha='center', fontsize=9, color='gray')
        
        pdf.savefig(fig)
        plt.close()
        
        # ── PÁGINA 2: Histogramas de Longitud (Lineal y Log10) ──
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 8.5))
        p2_title = "Distribución de Longitud de Lecturas" if is_es else "Read Length Distribution"
        top_p2 = set_bicolor_title(fig, p2_title, sample_name, y_top=0.965, max_title_width=56, max_sample_width=54, lang=lang)
        fig.subplots_adjust(top=min(0.85, top_p2), bottom=0.12, wspace=0.26)
        
        ax1.hist(lengths, bins=50, color='#3182ce', edgecolor='black', alpha=0.7)
        ax1.set_title("Escala Lineal" if is_es else "Linear Scale")
        ax1.set_xlabel("Longitud de lectura (bp)" if is_es else "Read length (bp)")
        ax1.set_ylabel("Frecuencia (N° lecturas)" if is_es else "Frequency (Read count)")
        ax1.grid(True, linestyle='--', alpha=0.5)
        
        log_lengths = np.log10(np.maximum(lengths, 1))
        ax2.hist(log_lengths, bins=50, color='#319795', edgecolor='black', alpha=0.7)
        ax2.set_title("Escala Log10" if is_es else "Log10 Scale")
        ax2.set_xlabel("Log10 Longitud de lectura (bp)" if is_es else "Log10 Read length (bp)")
        ax2.set_ylabel("Frecuencia (N° lecturas)" if is_es else "Frequency (Read count)")
        ax2.grid(True, linestyle='--', alpha=0.5)
        
        pdf.savefig(fig)
        plt.close()
        
        # ── PÁGINA 3: Visualización de Longitud vs Calidad (Solo para FASTQ con calidad) ──
        if fmt == 'fastq' and qualities is not None and len(qualities) > 0:
            fig = plt.figure(figsize=(11, 8.5))
            p3_title = "Longitud vs Calidad de Base (Estilo NanoPlot)" if is_es else "Read Length vs Base Quality (NanoPlot-style)"
            top_p3 = set_bicolor_title(fig, p3_title, sample_name, y_top=0.968, max_title_width=56, max_sample_width=54, lang=lang)
            gs = gridspec.GridSpec(4, 4, hspace=0.15, wspace=0.15, top=min(0.85, top_p3), bottom=0.10, left=0.10, right=0.95)
            
            sub_indices = representative_subsample(lengths, qualities, max_points=25000)
            sub_len = lengths[sub_indices]
            sub_qual = qualities[sub_indices]
            
            ax_main = fig.add_subplot(gs[1:4, 0:3])
            ax_top = fig.add_subplot(gs[0, 0:3], sharex=ax_main)
            ax_right = fig.add_subplot(gs[1:4, 3], sharey=ax_main)
            
            is_uniform_q40 = np.all(np.isclose(sub_qual, 40.0, atol=0.2)) or (len(sub_qual) > 0 and np.std(sub_qual) < 1e-2 and np.isclose(np.mean(sub_qual), 40.0, atol=0.5))
            
            ax_main.scatter(sub_len, sub_qual, alpha=0.35, s=6, color='#2b6cb0', edgecolors='none', rasterized=True)
            ax_main.set_xscale('log')
            ax_main.set_xlabel("Longitud de lectura (bp, Escala Log)" if is_es else "Read length (bp, Log Scale)")
            ax_main.set_ylabel("Calidad de base promedio (Phred Q)" if is_es else "Mean base quality (Phred Q)")
            ax_main.grid(True, linestyle='--', alpha=0.5)
            
            if is_uniform_q40:
                ax_main.set_ylim(39.0, 41.0)
                ax_main.set_yticks([39.0, 39.5, 40.0, 40.5, 41.0])
                bins_qual = np.linspace(39.0, 41.0, 21)
            else:
                ax_main.set_ylim(max(0, np.min(qualities) - 2), min(45, np.max(qualities) + 2))
                bins_qual = np.linspace(max(0, np.min(qualities)), max(10, np.max(qualities) + 2), 35)
            
            max_idx = np.argmax(lengths)
            ax_main.scatter([lengths[max_idx]], [qualities[max_idx]], color='#e53e3e', s=50, marker='*', 
                            edgecolors='black', linewidths=0.8, zorder=5, label=f'Max read: {lengths[max_idx]:,} bp (Q{qualities[max_idx]:.1f})')
            ax_main.legend(loc='lower left', fontsize=10, frameon=True)
            
            lo_len = max(1, int(np.min(lengths)))
            hi_len = max(lo_len + 1, int(np.max(lengths)))
            bins_len = np.logspace(np.log10(lo_len), np.log10(hi_len), 40)
            ax_top.hist(lengths, bins=bins_len, color='#3182ce', edgecolor='black', alpha=0.6, density=True)
            ax_top.set_xscale('log')
            ax_top.axis('off')
            
            ax_right.hist(qualities, bins=bins_qual, orientation='horizontal', color='#38a169', edgecolor='black', alpha=0.6, density=True)
            ax_right.axis('off')
            
            ax_info = fig.add_subplot(gs[0, 3])
            ax_info.axis('off')
            ax_info.text(0.0, 0.5, f"Total: {num_reads:,}\nSubsample: {len(sub_len):,}\nMed Q: {median_qual:.1f}\nN50: {n50:,} bp",
                         fontsize=9, color='#2d3748', va='center', bbox=dict(boxstyle='round,pad=0.4', facecolor='#edf2f7', edgecolor='#cbd5e0'))
            
            pdf.savefig(fig)
            plt.close()
            
        # ── PÁGINA (ÚLTIMA): Rendimiento Acumulado (Cumulative Yield) ──
        fig, ax = plt.subplots(figsize=(11, 8.5))
        p4_title = "Curva de Rendimiento Acumulado" if is_es else "Cumulative Yield Curve"
        top_p4 = set_bicolor_title(fig, p4_title, sample_name, y_top=0.965, max_title_width=56, max_sample_width=54, lang=lang)
        fig.subplots_adjust(top=min(0.84, top_p4), bottom=0.12)
        
        sorted_len = np.sort(lengths)[::-1]
        cum_yield_gb = np.cumsum(sorted_len) / 1e9
        
        ax.plot(sorted_len, cum_yield_gb, color='#805ad5', linewidth=3)
        ax.set_xscale('log')
        ax.set_xlabel("Longitud de lectura mínima (bp, Escala Log)" if is_es else "Minimum read length (bp, Log Scale)")
        ax.set_ylabel("Rendimiento acumulado (Gb)" if is_es else "Cumulative yield (Gb)")
        ax.set_title(
            "Rendimiento de bases al retener lecturas ≥ longitud mínima" if is_es
            else "Cumulative base yield retaining reads ≥ minimum length"
        )
        ax.grid(True, linestyle='--', alpha=0.5)
        
        n50_yield = np.interp(n50, sorted_len[::-1], cum_yield_gb[::-1])
        ax.scatter([n50], [n50_yield], color='#e53e3e', s=60, zorder=4)
        ax.annotate(f"N50: {n50:,} bp ({n50_yield:.2f} Gb)", (n50, n50_yield),
                    textcoords="offset points", xytext=(-20, 15),
                    arrowprops=dict(arrowstyle="->", color='#e53e3e'),
                    fontweight='bold', color='#e53e3e')
        
        pdf.savefig(fig)
        plt.close()
        
    print(f"Reporte PDF guardado exitosamente en: {out_pdf}")

if __name__ == '__main__':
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
        sys.exit("Usage: read_stats_minimal.py <input_fastq_or_fasta> <output_pdf> <sample_name> [output_tsv] [--lang en|es]")
        
    in_file = pos_args[0]
    out_pdf = pos_args[1]
    sample_name = pos_args[2]
    out_tsv = pos_args[3] if len(pos_args) > 3 else None
    
    generate_pdf(in_file, out_pdf, sample_name, out_tsv, lang=lang)
