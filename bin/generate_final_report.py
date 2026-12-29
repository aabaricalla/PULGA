#!/usr/bin/env python3
import sys
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp')
import re
import json
import textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

def get_fasta_metrics(fasta_path):
    if not os.path.exists(fasta_path) or os.path.getsize(fasta_path) == 0:
        return 0, 0, 0.0
    
    lengths = []
    total_len = 0
    gc_count = 0
    with open(fasta_path, 'r') as f:
        seq = []
        for line in f:
            line = line.strip()
            if line.startswith('>'):
                if seq:
                    s = "".join(seq).upper()
                    lengths.append(len(s))
                    total_len += len(s)
                    gc_count += s.count('G') + s.count('C')
                    seq = []
            else:
                seq.append(line)
        if seq:
            s = "".join(seq).upper()
            lengths.append(len(s))
            total_len += len(s)
            gc_count += s.count('G') + s.count('C')
            
    num_contigs = len(lengths)
    gc_content = (gc_count / total_len * 100) if total_len > 0 else 0.0
    return num_contigs, total_len, gc_content

def parse_initial_stats(stats_path):
    metrics = {}
    if not os.path.exists(stats_path):
        return metrics
    with open(stats_path, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) >= 2:
                metrics[parts[0]] = parts[1]
    return metrics

def safe_int(val, default=0):
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return default

def parse_comparison_tsv(comp_path):
    data = {}
    if comp_path and os.path.exists(comp_path) and os.path.getsize(comp_path) > 0:
        with open(comp_path, 'r') as f:
            header = f.readline().strip().split('\t')
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    metric = parts[0]
                    data[metric] = {
                        'raw': parts[1],
                        'filtered': parts[2],
                        'retention': parts[3]
                    }
    return data

def parse_assembly_stats(stats_path):
    molecules = []
    if not os.path.exists(stats_path):
        return molecules
    with open(stats_path, 'r') as f:
        header = f.readline().strip().split('\t')
        for line in f:
            parts = line.strip().split('\t')
            if len(parts) == len(header):
                row = dict(zip(header, parts))
                molecules.append(row)
    return molecules

def normalize_gene_name(raw_name):
    if not raw_name:
        return ""
    n = raw_name.strip().upper().replace("(", "_").replace(")", "").replace("-", "_")
    if n.startswith("GENE_"):
        n = n[5:]
    elif n.startswith("TRANSCRIPT_"):
        n = n[11:]
        
    aliases = {
        'COB': 'CYTB',
        'CO1': 'COX1', 'COXI': 'COX1',
        'CO2': 'COX2', 'COXII': 'COX2',
        'CO3': 'COX3', 'COXIII': 'COX3',
        'ND1': 'NAD1', 'ND2': 'NAD2', 'ND3': 'NAD3',
        'ND4': 'NAD4', 'ND4L': 'NAD4L', 'ND5': 'NAD5', 'ND6': 'NAD6',
        'A6': 'ATP6', 'A8': 'ATP8',
    }
    return aliases.get(n, n)

def parse_annotation_comparison_tsv(tsv_path):
    data = {}
    if tsv_path and os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 0:
        with open(tsv_path, 'r') as f:
            header = f.readline().strip().split('\t')
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 8:
                    sym = normalize_gene_name(parts[0])
                    data[sym] = {
                        'raw_symbol': parts[0],
                        'ref_len': parts[1],
                        'ref_coords': parts[2],
                        'mitos_len': parts[3],
                        'mitos_coords': parts[4],
                        'mitofinder_len': parts[5],
                        'mitofinder_coords': parts[6],
                        'status': parts[7]
                    }
    return data

def parse_mitos_gff(gff_path):
    # Set estándar de 13 PCGs y 2 rRNAs en mitocondrias de metazoos
    standard_pcgs = {"ATP6", "ATP8", "COX1", "COX2", "COX3", "CYTB", "NAD1", "NAD2", "NAD3", "NAD4", "NAD4L", "NAD5", "NAD6"}

    found_pcgs = set()
    found_rrnas = set()
    tRNAs_count = 0
    seen_loci = set()
    genes_list = []

    if os.path.exists(gff_path) and os.path.getsize(gff_path) > 0:
        with open(gff_path, 'r') as f:
            for line in f:
                if line.startswith('#') or not line.strip():
                    continue
                parts = line.strip().split('\t')
                if len(parts) < 9:
                    continue
                feature_type = parts[2].lower()
                # Ignorar sub-features redundantes para evitar conteo 2-3x
                if feature_type not in ('gene', 'cds', 'trna', 'rrna'):
                    continue
                chrom, start_s, end_s, strand = parts[0], parts[3], parts[4], parts[6]
                attributes = parts[8]
                # Priorizar Name=/gene= sobre ID=
                name_match = (
                    re.search(r'(?i)\bName=([^;]+)', attributes)
                    or re.search(r'(?i)\bgene=([^;]+)', attributes)
                    or re.search(r'(?i)\bID=([^;]+)', attributes)
                )
                if name_match:
                    raw_name = name_match.group(1).strip().strip('"\'')
                    name = normalize_gene_name(raw_name)
                    locus_key = (chrom, start_s, end_s, strand, name)
                    if locus_key in seen_loci:
                        continue
                    seen_loci.add(locus_key)
                    genes_list.append(name)
                    if name in standard_pcgs:
                        found_pcgs.add(name)
                    elif feature_type == 'rrna' or "RRNL" in name or "16S" in name:
                        if "RRNS" in name or "12S" in name:
                            found_rrnas.add("RRNS")
                        else:
                            found_rrnas.add("RRNL")
                    elif "RRNS" in name or "12S" in name:
                        found_rrnas.add("RRNS")
                    elif feature_type == 'trna' or name.startswith('TRN'):
                        tRNAs_count += 1

    standard_pcgs_list = list(standard_pcgs)
    lost_pcgs = [g for g in standard_pcgs_list if g not in found_pcgs]

    return {
        'found_pcgs': list(found_pcgs),
        'lost_pcgs': lost_pcgs,
        'found_rrnas': list(found_rrnas),
        'tRNAs_count': tRNAs_count,
        'total_genes': len(genes_list)
    }

def read_file_content(path):
    if not os.path.exists(path):
        return "No disponible.\n"
    with open(path, 'r') as f:
        return f.read()

def parse_homopolymer_tsv(tsv_path):
    corrections = []
    if tsv_path and os.path.exists(tsv_path) and os.path.getsize(tsv_path) > 0:
        with open(tsv_path, 'r') as f:
            header = None
            for line in f:
                line = line.strip()
                if not line:
                    continue
                parts = line.split('\t')
                if header is None:
                    header = [p.lower() for p in parts]
                else:
                    if len(parts) == len(header):
                        corrections.append(dict(zip(header, parts)))
    return corrections

def main():
    raw_args = sys.argv[1:]
    lang = 'en'
    provenance_json_path = None
    polishing_json_path = None
    pos_args = []
    i = 0
    while i < len(raw_args):
        if raw_args[i] == '--lang' and i + 1 < len(raw_args):
            lang = raw_args[i + 1].strip().lower()
            i += 2
        elif raw_args[i].startswith('--lang='):
            lang = raw_args[i].split('=', 1)[1].strip().lower()
            i += 1
        elif raw_args[i] == '--provenance-json' and i + 1 < len(raw_args):
            provenance_json_path = raw_args[i + 1].strip()
            i += 2
        elif raw_args[i].startswith('--provenance-json='):
            provenance_json_path = raw_args[i].split('=', 1)[1].strip()
            i += 1
        elif raw_args[i] == '--polishing-json' and i + 1 < len(raw_args):
            polishing_json_path = raw_args[i + 1].strip()
            i += 2
        elif raw_args[i].startswith('--polishing-json='):
            polishing_json_path = raw_args[i].split('=', 1)[1].strip()
            i += 1
        else:
            pos_args.append(raw_args[i])
            i += 1
    if lang not in ('en', 'es'):
        lang = 'en'
    is_es = (lang == 'es')

    if len(pos_args) < 13:
        sys.exit("Usage: generate_final_report.py <sample_id> <initial_stats_tsv> <raw_fasta> <final_fasta> <assembly_stats_tsv> <mitos_gff> <gene_check_txt> <ref_compare_txt> <gbdraw_png> <depth_tsv> <circularization_json> <output_txt> <output_pdf> [filtering_comp_tsv] [homopolymer_tsv] [annotation_comp_tsv] [rotation_json] [--lang en|es]")
        
    sample_id = pos_args[0]
    initial_stats_path = pos_args[1]
    raw_fasta_path = pos_args[2]
    final_fasta_path = pos_args[3]
    assembly_stats_path = pos_args[4]
    mitos_gff_path = pos_args[5]
    gene_check_path = pos_args[6]
    ref_compare_path = pos_args[7]
    gbdraw_png_path = pos_args[8]
    depth_tsv_path = pos_args[9]
    circ_json_path = pos_args[10]
    output_txt = pos_args[11]
    output_pdf = pos_args[12]
    filtering_comp_path = pos_args[13] if len(pos_args) > 13 and pos_args[13] not in ("", "NONE") else None
    homopolymer_tsv_path = pos_args[14] if len(pos_args) > 14 and pos_args[14] not in ("", "NONE") else None
    annotation_comp_path = pos_args[15] if len(pos_args) > 15 and pos_args[15] not in ("", "NONE") else None
    rotation_json_path = pos_args[16] if len(pos_args) > 16 and pos_args[16] not in ("", "NONE") else None
    
    # 1. Cargar datos
    read_metrics = parse_initial_stats(initial_stats_path)
    comp_data = parse_comparison_tsv(filtering_comp_path)
    hp_corrections = parse_homopolymer_tsv(homopolymer_tsv_path)
    raw_contigs, raw_len, raw_gc = get_fasta_metrics(raw_fasta_path)
    final_contigs, final_len, final_gc = get_fasta_metrics(final_fasta_path)
    molecules = parse_assembly_stats(assembly_stats_path)
    gene_metrics = parse_mitos_gff(mitos_gff_path)
    
    if annotation_comp_path and os.path.exists(annotation_comp_path):
        dual_data = parse_annotation_comparison_tsv(annotation_comp_path)
    else:
        sample_dir = os.path.dirname(os.path.abspath(final_fasta_path))
        comp_new = os.path.join(sample_dir, "10_annotation_comparison", f"{sample_id}_annotation_comparison.tsv")
        comp_old = os.path.join(sample_dir, "annotation_comparison", f"{sample_id}_annotation_comparison.tsv")
        dual_data = parse_annotation_comparison_tsv(comp_new if os.path.exists(comp_new) else comp_old)
    
    # Cargar JSON de circularización / topología filtrada
    circ_data = {}
    if os.path.exists(circ_json_path) and os.path.getsize(circ_json_path) > 0:
        try:
            with open(circ_json_path, 'r') as f:
                circ_data = json.load(f)
            # Compatibilidad con assembly_topology.json de FILTER_ASSEMBLY
            if "circular" not in circ_data and "circular_contigs" in circ_data:
                circ_data["circular"] = int(circ_data.get("circular_contigs", 0)) > 0
                circ_data.setdefault("gfa_reason", circ_data.get("topology", ""))
        except Exception as e:
            print(f"Error cargando JSON de circularización: {e}", file=sys.stderr)

    # Fusionar metadatos de rotación emitidos por ROTATE_ASSEMBLY
    if rotation_json_path and os.path.exists(rotation_json_path) and os.path.getsize(rotation_json_path) > 0:
        try:
            with open(rotation_json_path, 'r') as f:
                rot_data = json.load(f)
            circ_data.update(rot_data)
        except Exception as e:
            print(f"Error cargando JSON de rotación: {e}", file=sys.stderr)

    # Cargar procedencia de ensamblaje (Autocycler / fallback) y estado de pulido (Medaka)
    prov_data = {}
    if provenance_json_path and os.path.exists(provenance_json_path) and os.path.getsize(provenance_json_path) > 0:
        try:
            with open(provenance_json_path, 'r', encoding='utf-8') as f:
                prov_data = json.load(f)
        except Exception as e:
            print(f"Error cargando JSON de procedencia: {e}", file=sys.stderr)

    polish_data = {}
    if polishing_json_path and os.path.exists(polishing_json_path) and os.path.getsize(polishing_json_path) > 0:
        try:
            with open(polishing_json_path, 'r', encoding='utf-8') as f:
                polish_data = json.load(f)
        except Exception as e:
            print(f"Error cargando JSON de pulido: {e}", file=sys.stderr)

    prov_str = None
    if prov_data:
        p_src = str(prov_data.get("provenance", prov_data.get("source", "unknown")))
        p_det = str(prov_data.get("detail", "")).strip()
        prov_str = f"{p_src} ({p_det})" if p_det and p_det != "none" else p_src

    polish_str = None
    if polish_data:
        ps = str(polish_data.get("status", "unknown"))
        pm = str(polish_data.get("model", "")).strip()
        if "failed" in ps:
            polish_str = f"[WARNING] {ps} ({pm})" if pm and pm != "none" else f"[WARNING] {ps}"
        else:
            polish_str = f"{ps} ({pm})" if pm and pm != "none" else ps
            
    # Determinar tipo de ensamble
    if is_es:
        assembly_type = "Molécula Única (Cromosoma Mitocondrial Consolidado)"
        if final_contigs > 1:
            assembly_type = f"Múltiples Moléculas ({final_contigs} contigs / multipartito)"
        elif final_contigs == 0:
            assembly_type = "Ensamblaje Fallido o Vacío"
    else:
        assembly_type = "Single Molecule (Consolidated Mitochondrial Chromosome)"
        if final_contigs > 1:
            assembly_type = f"Multiple Molecules ({final_contigs} contigs / multipartite)"
        elif final_contigs == 0:
            assembly_type = "Failed or Empty Assembly"

    raw_qual_val = read_metrics.get('mean_read_quality', 'NA')
    try:
        raw_qual_str = f"{float(raw_qual_val):.2f}"
    except (ValueError, TypeError):
        raw_qual_str = "NA (FASTA)"

    # 2. Generar Reporte de Texto (TXT)
    with open(output_txt, 'w', encoding='utf-8') as out:
        out.write("=================================================================\n")
        if is_es:
            out.write("REPORTE CONSOLIDADO FINAL DE PULGA (MITOGENOMA)\n")
            out.write(f"Muestra: {sample_id}\n")
        else:
            out.write("PULGA FINAL CONSOLIDATED MITOGENOME REPORT\n")
            out.write(f"Sample: {sample_id}\n")
        out.write("=================================================================\n\n")
        
        if is_es:
            out.write("1. METADATOS DE ARCHIVOS\n")
            out.write(f"  - FASTA Consenso Original:  {raw_fasta_path}\n")
            out.write(f"  - FASTA Ensamblaje Final:   {final_fasta_path}\n")
            out.write(f"  - Tipo de Ensamblaje:       {assembly_type}\n\n")
            out.write("2. MÉTRICAS DE LECTURAS Y FILTRADO MITOCONDRIAL (DIAMOND)\n")
            out.write(f"  - Total Lecturas Crudas:    {int(float(read_metrics.get('total_reads', 0))):,}\n")
            out.write(f"  - Total Bases Crudas:       {int(float(read_metrics.get('total_bases', 0))):,} bp\n")
            out.write(f"  - N50 Lecturas Crudas:      {int(float(read_metrics.get('n50_read_length', 0))):,} bp\n")
            out.write(f"  - Calidad Media (Phred):    {raw_qual_str}\n")
        else:
            out.write("1. FILE METADATA\n")
            out.write(f"  - Raw Consensus FASTA:      {raw_fasta_path}\n")
            out.write(f"  - Final Assembly FASTA:     {final_fasta_path}\n")
            out.write(f"  - Assembly Structure:       {assembly_type}\n\n")
            out.write("2. READ METRICS & MITOCHONDRIAL FILTERING (DIAMOND)\n")
            out.write(f"  - Total Raw Reads:          {int(float(read_metrics.get('total_reads', 0))):,}\n")
            out.write(f"  - Total Raw Bases:          {int(float(read_metrics.get('total_bases', 0))):,} bp\n")
            out.write(f"  - Raw Read N50:             {int(float(read_metrics.get('n50_read_length', 0))):,} bp\n")
            out.write(f"  - Mean Quality (Phred):     {raw_qual_str}\n")
        if comp_data:
            tot_r = comp_data.get('total_reads', {})
            tot_b = comp_data.get('total_bases', {})
            n50_r = comp_data.get('n50_read_length', {})
            if is_es:
                out.write(f"  - Lecturas Filtradas (MT):  {safe_int(tot_r.get('filtered', 0)):,} (Retención: {tot_r.get('retention', '-')})\n")
                out.write(f"  - Bases Filtradas (MT):     {safe_int(tot_b.get('filtered', 0)):,} bp (Retención: {tot_b.get('retention', '-')})\n")
                out.write(f"  - N50 Lecturas Filtradas:   {safe_int(n50_r.get('filtered', 0)):,} bp\n")
            else:
                out.write(f"  - Filtered MT Reads:        {safe_int(tot_r.get('filtered', 0)):,} (Retention: {tot_r.get('retention', '-')})\n")
                out.write(f"  - Filtered MT Bases:        {safe_int(tot_b.get('filtered', 0)):,} bp (Retention: {tot_b.get('retention', '-')})\n")
                out.write(f"  - Filtered Read N50:        {safe_int(n50_r.get('filtered', 0)):,} bp\n")
        out.write("\n")
        
        is_circ = circ_data.get("circular", False)
        if is_es:
            out.write("3. CHEQUEO DE CIRCULARIZACIÓN Y RECORTE\n")
            out.write(f"  - ¿Es circular?:            {'Sí' if is_circ else 'No'}\n")
            if is_circ:
                out.write(f"  - Método de detección:      Minimap2: {circ_data.get('overlap_detected', False)} | GFA: {circ_data.get('gfa_circular', False)} ({circ_data.get('gfa_reason', '')})\n")
                out.write(f"  - Solapamiento recortado:   {circ_data.get('trimmed_bases', 0)} bp\n")
                if circ_data.get("rotated", False):
                    out.write(f"  - Rotación a gen diana:     Sí, rotado a '{circ_data.get('rotation_gene', 'trnF')}' (Posición: {circ_data.get('rotation_start_pos', 0)}, Hebra: {circ_data.get('rotation_strand', '+')})\n")
                else:
                    out.write("  - Rotación a gen diana:     No realizada o fallida.\n")
        else:
            out.write("3. CIRCULARIZATION & ROTATION CHECK\n")
            out.write(f"  - Circular?:                {'Yes' if is_circ else 'No'}\n")
            if is_circ:
                out.write(f"  - Detection method:         Minimap2: {circ_data.get('overlap_detected', False)} | GFA: {circ_data.get('gfa_circular', False)} ({circ_data.get('gfa_reason', '')})\n")
                out.write(f"  - Trimmed overlap:          {circ_data.get('trimmed_bases', 0)} bp\n")
                if circ_data.get("rotated", False):
                    out.write(f"  - Target gene rotation:     Yes, rotated to '{circ_data.get('rotation_gene', 'trnF')}' (Position: {circ_data.get('rotation_start_pos', 0)}, Strand: {circ_data.get('rotation_strand', '+')})\n")
                else:
                    out.write("  - Target gene rotation:     Not performed or failed.\n")
        out.write("\n")
        
        if is_es:
            out.write("4. MÉTRICAS DEL ENSAMBLAJE (ANTES VS DESPUÉS DE CORRECCIÓN/PULIDO)\n")
            if prov_str:
                out.write(f"  - Origen del Ensamblaje:     {prov_str}\n")
            if polish_str:
                out.write(f"  - Estado de Pulido (Medaka): {polish_str}\n")
            out.write(f"  - Contigs Iniciales (Crudo): {raw_contigs}\n")
            out.write(f"  - Longitud Inicial (Crudo):  {raw_len:,} bp\n")
            out.write(f"  - GC Inicial (Crudo):        {raw_gc:.2f}%\n")
            out.write(f"  - Contigs Finales (Pulido):  {final_contigs}\n")
            out.write(f"  - Longitud Final (Pulido):   {final_len:,} bp\n")
            out.write(f"  - GC Final (Pulido):         {final_gc:.2f}%\n\n")
            out.write("5. MÉTRICAS DE VALIDACIÓN Y COBERTURA (MAPEO)\n")
        else:
            out.write("4. ASSEMBLY METRICS (RAW VS POLISHED/CURATED)\n")
            if prov_str:
                out.write(f"  - Assembly Provenance:       {prov_str}\n")
            if polish_str:
                out.write(f"  - Polishing Status (Medaka): {polish_str}\n")
            out.write(f"  - Initial Contigs (Raw):     {raw_contigs}\n")
            out.write(f"  - Initial Length (Raw):      {raw_len:,} bp\n")
            out.write(f"  - Initial GC (Raw):          {raw_gc:.2f}%\n")
            out.write(f"  - Final Contigs (Polished):  {final_contigs}\n")
            out.write(f"  - Final Length (Polished):   {final_len:,} bp\n")
            out.write(f"  - Final GC (Polished):       {final_gc:.2f}%\n\n")
            out.write("5. MAPPING VALIDATION & COVERAGE METRICS\n")
        if molecules:
            m = molecules[0]
            mapped_cnt = int(float(m.get('mapped_reads', 0)))
            out.write(f"  - {'Lecturas Mapeadas' if is_es else 'Mapped Reads'}:        {mapped_cnt:,}\n")
            mapped_n50_raw = m.get('mapped_reads_n50', m.get('mapped_n50', 0))
            try:
                mapped_n50_int = int(float(mapped_n50_raw))
                if mapped_n50_int > 0:
                    out.write(f"  - {'N50 Lecturas Mapeadas' if is_es else 'Mapped Reads N50'}:    {mapped_n50_int:,} bp\n")
            except Exception:
                pass
            out.write(f"  - {'Lecturas Totales' if is_es else 'Total Reads'}:         {int(float(m.get('total_reads', 0))):,}\n")
            out.write(f"  - {'Tasa Global Mapeo' if is_es else 'Overall Mapping Rate'}: {m.get('mapping_rate (%)', '0.00')}%\n")
            out.write(f"  - {'Desglose por contig en ensamble' if is_es else 'Per-contig breakdown'}:\n")
            for mol in molecules:
                out.write(f"    * {mol['molecule_id']} | {'Longitud' if is_es else 'Length'}: {mol['length']} bp | {'Profundidad Media' if is_es else 'Mean Depth'}: {float(mol['average_depth']):.2f}x\n")
        else:
            out.write("  - No hay datos de mapeo o cobertura disponibles.\n" if is_es else "  - No mapping or coverage data available.\n")
        out.write("\n")
        
        if is_es:
            out.write("6. RESUMEN DE GENES MITOCONDRIALES (MITOS2 Y ANOTACIÓN DUAL)\n")
            out.write(f"  - Total Genes Anotados:     {gene_metrics['total_genes']}\n")
            out.write(f"  - Proteínas Codificantes:   {len(gene_metrics['found_pcgs'])}/13 (MITOS2)\n")
            out.write(f"  - RNAs Ribosomales (rRNAs): {len(gene_metrics['found_rrnas'])}/2\n")
            out.write(f"  - RNAs de Transferencia:    {gene_metrics['tRNAs_count']}\n")
            if gene_metrics['lost_pcgs']:
                out.write(f"  - [!] Genes No Anotados por MITOS2: {', '.join(sorted(gene_metrics['lost_pcgs']))}\n")
            else:
                out.write("  - [✓] Todos los 13 genes codificantes mitocondriales fueron recuperados por MITOS2.\n")
        else:
            out.write("6. MITOCHONDRIAL GENE SUMMARY (MITOS2 & DUAL ANNOTATION)\n")
            out.write(f"  - Total Annotated Genes:    {gene_metrics['total_genes']}\n")
            out.write(f"  - Protein-Coding Genes:     {len(gene_metrics['found_pcgs'])}/13 (MITOS2)\n")
            out.write(f"  - Ribosomal RNAs (rRNAs):   {len(gene_metrics['found_rrnas'])}/2\n")
            out.write(f"  - Transfer RNAs (tRNAs):    {gene_metrics['tRNAs_count']}\n")
            if gene_metrics['lost_pcgs']:
                out.write(f"  - [!] PCGs Not Annotated by MITOS2: {', '.join(sorted(gene_metrics['lost_pcgs']))}\n")
            else:
                out.write("  - [✓] All 13 mitochondrial protein-coding genes were recovered by MITOS2.\n")
            
        if dual_data:
            dual_recovered = []
            for g in sorted(gene_metrics['lost_pcgs']):
                entry = dual_data.get(g)
                if not entry and g.startswith("NAD"):
                    entry = dual_data.get("ND" + g[3:])
                if entry and entry['mitofinder_len'] != "NOT_FOUND":
                    dual_recovered.append(f"{g} ({'recuperado por' if is_es else 'recovered by'} MitoFinder: {entry['mitofinder_len']} bp, {entry['status']})")
            if dual_recovered:
                out.write(f"  - [✓] {'RECUPERACIÓN COMPLEMENTARIA (Anotación DUAL)' if is_es else 'COMPLEMENTARY RECOVERY (Dual Annotation)'}:\n")
                for r in dual_recovered:
                    out.write(f"    * {r}\n")
        out.write("\n")
        
        out.write("7. CHEQUEO DE ORIENTACIÓN Y DIRECCIÓN DE GENES\n" if is_es else "7. GENE ORIENTATION & ORDER CHECK\n")
        out.write(read_file_content(gene_check_path))
        out.write("\n")
        
        out.write("8. COMPARACIÓN CONTRA MITOCONDRIAL DE REFERENCIA\n" if is_es else "8. COMPARISON AGAINST REFERENCE MITOGENOME\n")
        out.write(read_file_content(ref_compare_path))
        out.write("\n")
        
        out.write("9. AUDITORÍA Y CURACIÓN DE HOMOPOLÍMEROS EN LECTURAS (BAM)\n" if is_es else "9. BAM-GUIDED HOMOPOLYMER FRAMESHIFT CURATION\n")
        out.write("=================================================================\n")
        if hp_corrections:
            out.write(f"{'Total de genes corregidos' if is_es else 'Total curated genes'}: {len(hp_corrections)}\n")
            for c in hp_corrections:
                gene = c.get('gene', 'CDS')
                pos = c.get('position_assembly', '-')
                motif = c.get('homopolymer_motif', '-')
                hp_len = c.get('homopolymer_length', '-')
                depth = c.get('read_depth_bam', '-')
                action = c.get('action', '-')
                base = c.get('base', '')
                stops_b = c.get('internal_stops_before', '-')
                stops_a = c.get('internal_stops_after', '-')
                prot_len = c.get('restored_protein_length_aa', '-')
                out.write(f"  - {gene} (pos {pos}): {motif} ({hp_len} bp) | BAM: {depth}x | {action} {base} | Stops: {stops_b} -> {stops_a} ({prot_len} aa)\n")
        else:
            out.write("No se requirieron correcciones de homopolímeros en regiones CDS.\n" if is_es else "No homopolymer frameshift corrections were required in CDS regions.\n")
        out.write("\n")
        
    print(f"Reporte TXT consolidado final guardado en: {output_txt}")
    
    # 3. Generar Reporte PDF (Multipage sin desbordes de margen ni tabla)
    with PdfPages(output_pdf) as pdf:
        
        # ── PÁGINA 1: Tabla de Estadísticas y Métricas ──
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.set_position([0.05, 0.08, 0.90, 0.80])
        ax.axis('off')
        
        wrapped_sample = textwrap.fill(sample_id, width=48)
        p1_title = "Reporte Consolidado de Mitogenoma (PULGA)" if is_es else "PULGA Consolidated Mitogenome Report"
        fig.text(0.5, 0.965, p1_title, ha='center', va='top',
                 fontsize=15.5, fontweight='bold', color='#1a365d')
        fig.text(0.5, 0.930, f"{'Muestra' if is_es else 'Sample'}: {wrapped_sample}", ha='center', va='top',
                 fontsize=11.5, color='#4a5568')
        
        mapped_val = molecules[0].get('mapped_reads', '0') if molecules else '0'
        mapped_n50_val = molecules[0].get('mapped_reads_n50', molecules[0].get('mapped_n50', '0')) if molecules else '0'
        map_rate_val = molecules[0].get('mapping_rate (%)', '0.00') if molecules else '0.00'
        if molecules:
            try:
                tot_l = sum(float(m.get('length', 0)) for m in molecules)
                avg_depth_val = (
                    sum(float(m.get('length', 0)) * float(m.get('average_depth', 0)) for m in molecules) / tot_l
                    if tot_l > 0 else float(molecules[0].get('average_depth', 0))
                )
            except Exception:
                avg_depth_val = 0.0
        else:
            avg_depth_val = 0.0
        
        try:
            mapped_val_int = f"{int(float(mapped_val)):,}"
        except Exception:
            mapped_val_int = mapped_val
            
        try:
            n50_num = int(float(mapped_n50_val))
            mapped_n50_str = f"{n50_num:,} bp" if n50_num > 0 else "NA"
        except Exception:
            mapped_n50_str = "NA"
            
        if is_es:
            circ_status_str = "No circular"
            if circ_data.get("circular", False):
                circ_status_str = f"Sí (Recorte: {circ_data.get('trimmed_bases', 0)} bp"
                if circ_data.get("rotated", False):
                    circ_status_str += f", Rotado a {circ_data.get('rotation_gene', 'trnF')})"
                else:
                    circ_status_str += ")"
            table_data = [
                ["Categoría", "Métrica / Parámetro", "Valor"],
                ["Estructura", "Tipo de Ensamblaje", assembly_type],
                ["Estructura", "Circularización", circ_status_str],
                ["Lecturas", "Total Lecturas Crudas", f"{int(float(read_metrics.get('total_reads', 0))):,}"],
                ["Lecturas", "Longitud N50 reads", f"{int(float(read_metrics.get('n50_read_length', 0))):,} bp"],
                ["Lecturas", "Calidad Media (Phred)", raw_qual_str]
            ]
            if comp_data:
                tot_r = comp_data.get('total_reads', {})
                tot_b = comp_data.get('total_bases', {})
                n50_r = comp_data.get('n50_read_length', {})
                table_data.extend([
                    ["Filtrado MT", "Reads Retenidas (DIAMOND)", f"{safe_int(tot_r.get('filtered', 0)):,} ({tot_r.get('retention', '-')})"],
                    ["Filtrado MT", "Bases Retenidas (DIAMOND)", f"{safe_int(tot_b.get('filtered', 0)):,} bp ({tot_b.get('retention', '-')})"],
                    ["Filtrado MT", "N50 Reads Filtradas", f"{safe_int(n50_r.get('filtered', 0)):,} bp"]
                ])
            if prov_str:
                table_data.append(["Ensamblaje", "Origen del Ensamblaje", prov_str])
            if polish_str:
                table_data.append(["Pulido", "Estado de Medaka", polish_str])
            table_data.extend([
                ["Ensamblaje", "Contigs Iniciales (Crudo)", f"{raw_contigs}"],
                ["Ensamblaje", "Longitud Inicial (Crudo)", f"{raw_len:,} bp"],
                ["Ensamblaje", "Contigs Finales (Pulido)", f"{final_contigs}"],
                ["Ensamblaje", "Longitud Final (Pulido)", f"{final_len:,} bp"],
                ["Ensamblaje", "Contenido GC Final", f"{final_gc:.2f}%"],
                ["Mapeo", "Lecturas Mapeadas", mapped_val_int],
                ["Mapeo", "N50 Lecturas Mapeadas", mapped_n50_str],
                ["Mapeo", "Tasa Global de Mapeo", f"{map_rate_val}%"],
                ["Mapeo", "Profundidad Promedio", f"{float(avg_depth_val):.2f}x"],
                ["Anotación", "Genes Totales Anotados", f"{gene_metrics['total_genes']}"],
                ["Anotación", "Proteínas (MITOS2)", f"{len(gene_metrics['found_pcgs'])}/13"],
                ["Anotación", "rRNAs Recuperados", f"{len(gene_metrics['found_rrnas'])}/2"],
                ["Anotación", "tRNAs Detectados", f"{gene_metrics['tRNAs_count']}"]
            ])
            if dual_data:
                exact_cnt = sum(1 for v in dual_data.values() if "Exact" in str(v.get("status", "")))
                table_data.append(["Anotación Dual", "Concordancia MITOS2/MF", f"{exact_cnt}/{len(dual_data)} elementos exactos"])
            if hp_corrections:
                table_data.append(["Curación", "Homopolímeros Curados (BAM)", f"{len(hp_corrections)} genes ({', '.join([c.get('gene', '') for c in hp_corrections])})"])
        else:
            circ_status_str = "Not circular"
            if circ_data.get("circular", False):
                circ_status_str = f"Yes (Trimmed: {circ_data.get('trimmed_bases', 0)} bp"
                if circ_data.get("rotated", False):
                    circ_status_str += f", Rotated to {circ_data.get('rotation_gene', 'trnF')})"
                else:
                    circ_status_str += ")"
            table_data = [
                ["Category", "Metric / Parameter", "Value"],
                ["Structure", "Assembly Type", assembly_type],
                ["Structure", "Circularization", circ_status_str],
                ["Reads", "Total Raw Reads", f"{int(float(read_metrics.get('total_reads', 0))):,}"],
                ["Reads", "Raw Read N50", f"{int(float(read_metrics.get('n50_read_length', 0))):,} bp"],
                ["Reads", "Mean Quality (Phred)", raw_qual_str]
            ]
            if comp_data:
                tot_r = comp_data.get('total_reads', {})
                tot_b = comp_data.get('total_bases', {})
                n50_r = comp_data.get('n50_read_length', {})
                table_data.extend([
                    ["MT Filtering", "Retained Reads (DIAMOND)", f"{safe_int(tot_r.get('filtered', 0)):,} ({tot_r.get('retention', '-')})"],
                    ["MT Filtering", "Retained Bases (DIAMOND)", f"{safe_int(tot_b.get('filtered', 0)):,} bp ({tot_b.get('retention', '-')})"],
                    ["MT Filtering", "Filtered Read N50", f"{safe_int(n50_r.get('filtered', 0)):,} bp"]
                ])
            if prov_str:
                table_data.append(["Assembly", "Assembly Provenance", prov_str])
            if polish_str:
                table_data.append(["Polishing", "Medaka Status", polish_str])
            table_data.extend([
                ["Assembly", "Initial Contigs (Raw)", f"{raw_contigs}"],
                ["Assembly", "Initial Length (Raw)", f"{raw_len:,} bp"],
                ["Assembly", "Final Contigs (Polished)", f"{final_contigs}"],
                ["Assembly", "Final Length (Polished)", f"{final_len:,} bp"],
                ["Assembly", "Final GC Content", f"{final_gc:.2f}%"],
                ["Mapping", "Mapped Reads", mapped_val_int],
                ["Mapping", "Mapped Reads N50", mapped_n50_str],
                ["Mapping", "Overall Mapping Rate", f"{map_rate_val}%"],
                ["Mapping", "Mean Sequencing Depth", f"{float(avg_depth_val):.2f}x"],
                ["Annotation", "Total Annotated Genes", f"{gene_metrics['total_genes']}"],
                ["Annotation", "Protein-Coding Genes (MITOS2)", f"{len(gene_metrics['found_pcgs'])}/13"],
                ["Annotation", "Recovered rRNAs", f"{len(gene_metrics['found_rrnas'])}/2"],
                ["Annotation", "Detected tRNAs", f"{gene_metrics['tRNAs_count']}"]
            ])
            if dual_data:
                exact_cnt = sum(1 for v in dual_data.values() if "Exact" in str(v.get("status", "")))
                table_data.append(["Dual Annotation", "MITOS2/MitoFinder Concordance", f"{exact_cnt}/{len(dual_data)} exact matches"])
            if hp_corrections:
                table_data.append(["Curation", "Curated Homopolymers (BAM)", f"{len(hp_corrections)} genes ({', '.join([c.get('gene', '') for c in hp_corrections])})"])

        # Envolver celdas largas y escalar altura por fila para evitar cualquier desborde
        col_widths = [0.20, 0.36, 0.44]
        col_char_limits = [18, 33, 40]
        wrapped_rows = []
        row_line_counts = []
        for row in table_data:
            wrow = [textwrap.fill(str(row[j]), width=col_char_limits[j]) for j in range(3)]
            wrapped_rows.append(wrow)
            row_line_counts.append(max(c.count('\n') + 1 for c in wrow))

        table = ax.table(cellText=wrapped_rows, colWidths=col_widths, loc='center', cellLoc='left')
        table.auto_set_font_size(False)
        table.set_fontsize(8.5)

        total_line_units = sum(row_line_counts) + 0.5 * len(row_line_counts)
        unit_h = min(0.024, 0.94 / max(total_line_units, 1))
        for i in range(len(wrapped_rows)):
            row_h = unit_h * (row_line_counts[i] + 0.5)
            for j in range(3):
                cell = table[(i, j)]
                cell.set_height(row_h)
                cell.set_edgecolor('#cbd5e0')
                if i == 0:
                    cell.set_text_props(weight='bold', color='white')
                    cell.set_facecolor('#2b6cb0')
                else:
                    cell.set_facecolor('#f7fafc' if i % 2 == 0 else '#edf2f7')
                        
        fig.text(0.5, 0.04,
                 "Generado automáticamente por PULGA" if is_es else "Automatically generated by PULGA",
                 ha='center', fontsize=8.5, color='gray')
        pdf.savefig(fig, dpi=300)
        plt.close()
        
        # ── PÁGINA 2: Visualización Genómica con gbdraw ──
        fig, ax = plt.subplots(figsize=(11, 8.5))
        ax.axis('off')
        p2_t = f"Mapa del Genoma Mitocondrial Anotado\n{sample_id}" if is_es else f"Annotated Mitochondrial Genome Map\n{sample_id}"
        fig.suptitle(textwrap.fill(p2_t, width=65, replace_whitespace=False), fontsize=13.5, fontweight='bold', color='#1a365d', y=0.97)
        
        if os.path.exists(gbdraw_png_path):
            try:
                img = plt.imread(gbdraw_png_path)
                ax.set_position([0.02, 0.04, 0.96, 0.87])
                ax.imshow(img, interpolation='lanczos', resample=True)
            except Exception as e:
                ax.text(0.5, 0.5, f"{'Error cargando imagen de gbdraw' if is_es else 'Error loading gbdraw image'}:\n{e}", ha='center', va='center', color='red')
        else:
            ax.text(0.5, 0.5,
                    "La visualización circular (gbdraw) no está disponible." if is_es else "Circular visualization (gbdraw) is not available.",
                    ha='center', va='center', color='orange')
            
        pdf.savefig(fig, dpi=300)
        plt.close()
        
        # ── PÁGINA 3: Histograma de Cobertura y Profundidad ──
        fig, ax = plt.subplots(figsize=(11, 8.5))
        p3_t = f"Perfil de Profundidad de Secuenciación\n{sample_id}" if is_es else f"Sequencing Depth Profile\n{sample_id}"
        fig.suptitle(p3_t, fontsize=14, fontweight='bold', color='#1a365d', y=0.97)
        fig.subplots_adjust(top=0.87, bottom=0.11, left=0.10, right=0.95)
        
        if os.path.exists(depth_tsv_path) and os.path.getsize(depth_tsv_path) > 0:
            positions = []
            depths = []
            contig_boundaries = []
            try:
                offset = 0
                prev_chrom = None
                max_pos_in_chrom = 0
                with open(depth_tsv_path, 'r') as f:
                    for line in f:
                        parts = line.strip().split('\t')
                        if len(parts) >= 3:
                            chrom_d = parts[0]
                            pos_d = int(parts[1])
                            dep_d = float(parts[2])
                            if prev_chrom is not None and chrom_d != prev_chrom:
                                offset += max_pos_in_chrom
                                contig_boundaries.append(offset)
                                max_pos_in_chrom = 0
                            prev_chrom = chrom_d
                            if pos_d > max_pos_in_chrom:
                                max_pos_in_chrom = pos_d
                            positions.append(offset + pos_d)
                            depths.append(dep_d)

                ax.plot(positions, depths, color='#3182ce', linewidth=1.5, label='Profundidad por base' if is_es else 'Per-base depth')
                ax.fill_between(positions, depths, color='#3182ce', alpha=0.3)
                for b_pos in contig_boundaries:
                    ax.axvline(b_pos, color='#718096', linestyle=':', linewidth=1.0)
                if is_es:
                    ax.set_xlabel("Posición Acumulada en el Genoma (bp)" if contig_boundaries else "Posición en el Genoma (bp)")
                    ax.set_ylabel("Profundidad de Lectura (x)")
                else:
                    ax.set_xlabel("Cumulative Genome Position (bp)" if contig_boundaries else "Genome Position (bp)")
                    ax.set_ylabel("Sequencing Depth (x)")
                ax.grid(True, linestyle='--', alpha=0.5)
                mean_d = np.mean(depths) if depths else 0.0
                ax.axhline(mean_d, color='#e53e3e', linestyle='--', label=f"{'Promedio' if is_es else 'Mean'} ({mean_d:.1f}x)")
                ax.legend()
            except Exception as e:
                ax.text(0.5, 0.5, f"{'Error graficando perfil de profundidad' if is_es else 'Error plotting depth profile'}:\n{e}", ha='center', va='center', color='red')
        else:
            ax.text(0.5, 0.5,
                    "Los datos de profundidad por base no están disponibles." if is_es else "Per-base depth data are not available.",
                    ha='center', va='center', color='orange')
            
        pdf.savefig(fig, dpi=300)
        plt.close()

        # ── PÁGINA 4: Reporte de Genes y Referencia (Texto en PDF sin desbordes) ──
        fig, ax = plt.subplots(figsize=(8.5, 11))
        ax.axis('off')
        p4_t = f"Chequeo de Consistencia y Comparación\n{sample_id}" if is_es else f"Consistency Check & Reference Comparison\n{sample_id}"
        fig.suptitle(p4_t, fontsize=13.5, fontweight='bold', color='#1a365d', y=0.965)
        
        g_check = read_file_content(gene_check_path)
        ref_comp = read_file_content(ref_compare_path)
        
        text_lines = ["ORIENTACIÓN Y DIRECCIÓN DE GENES:" if is_es else "GENE ORIENTATION & ORDER:"]
        for line in g_check.split('\n')[:18]:
            for wline in textwrap.wrap(f"  {line}", width=88) or ["  "]:
                text_lines.append(wline)
        text_lines.append("\n" + "-" * 60 + "\n")
        text_lines.append("COMPARACIÓN CONTRA REFERENCIA NCBI:" if is_es else "NCBI REFERENCE COMPARISON:")
        for line in ref_comp.split('\n')[:22]:
            for wline in textwrap.wrap(f"  {line}", width=88) or ["  "]:
                text_lines.append(wline)
            
        full_text = "\n".join(text_lines)
        ax.text(0.04, 0.90, full_text, fontsize=8, family='monospace', va='top', ha='left')
        
        pdf.savefig(fig, dpi=300)
        plt.close()
        
    print(f"Reporte PDF de alta calidad guardado en: {output_pdf}")

if __name__ == '__main__':
    main()
