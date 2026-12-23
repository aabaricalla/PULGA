#!/usr/bin/env python3
"""
bin/plot_mitos_annotation.py
----------------------------
Renderizador lineal de alta resolución (PNG 300 DPI + SVG vectorial) para
anotaciones MITOS2 (result.bed + FASTA) usando Matplotlib sin dependencias de
Biopython/ReportLab.

Características:
- Paleta ColorBrewer Set1:
    * PCG  (genes codificantes): Azul    (#377eb8)
    * tRNA (RNAs transferencia): Verde   (#4daf4a)
    * rRNA (RNAs ribosomales)  : Naranja (#ff7f0e -> Set1 #ff7f00)
- Todas las etiquetas en orientación horizontal (orden de lectura 0°).
- Líneas guía (leader lines) conectando cada gen con su etiqueta.
- Repulsión iterativa estilo ggrepel (1D + escalonamiento automático por niveles)
  para separar etiquetas de tRNAs y evitar cualquier superposición.
- Soporte bilingüe (--lang en|es) y soporte para genes que cruzan el origen circular.
"""

import argparse
import os
import textwrap
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp")
import numpy as np
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt
import matplotlib.patches as patches
from matplotlib.patches import Polygon

# Paleta ColorBrewer Set1
SET1_COLORS = {
    "PCG": "#377eb8",   # Set1 Blue
    "tRNA": "#4daf4a",  # Set1 Green
    "rRNA": "#ff7f00",  # Set1 Orange
}


def read_first_fasta_length(fasta_path: Path):
    """Lee la longitud y el ID del primer contig del FASTA (stdlib pura)."""
    rec_id = fasta_path.stem
    length = 0
    seen_header = False
    with open(fasta_path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if seen_header:
                    break
                rec_id = s[1:].split()[0]
                seen_header = True
            elif seen_header:
                length += len(s)
    return rec_id, length


def classify_feature(name: str) -> str:
    lname = name.strip().lower()
    if lname.startswith("trn"):
        return "tRNA"
    if lname.startswith("rrn") or lname in {"12s", "16s", "s-rrna", "l-rrna"}:
        return "rRNA"
    return "PCG"


def parse_bed_features(bed_path: Path):
    features = []
    with open(bed_path, "r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s or s.startswith("#") or s.startswith("track"):
                continue
            parts = s.split("\t")
            if len(parts) < 4:
                continue
            try:
                start = int(parts[1])
                end = int(parts[2])
            except ValueError:
                continue
            name = parts[3].strip()
            strand = 1 if (len(parts) < 6 or parts[5].strip() != "-") else -1
            ftype = classify_feature(name)
            features.append({
                "start": start,
                "end": end,
                "name": name,
                "strand": strand,
                "type": ftype,
            })
    return features


def repel_labels_1d(centers, widths, x_min, x_max, padding=140.0, max_iter=250):
    """
    Algoritmo iterativo de repulsión 1D (estilo ggrepel) para separar cajas de
    etiquetas sobre un mismo nivel horizontal respetando [x_min, x_max].
    """
    n = len(centers)
    if n == 0:
        return []
    order = np.argsort(centers)
    pos = np.array([centers[i] for i in order], dtype=float)
    w = np.array([widths[i] for i in order], dtype=float)

    for _ in range(max_iter):
        moved = False
        # Pasada izquierda -> derecha: resolver solapamientos entre vecinos
        for i in range(n - 1):
            min_dist = 0.5 * (w[i] + w[i + 1]) + padding
            overlap = min_dist - (pos[i + 1] - pos[i])
            if overlap > 0:
                shift = 0.52 * overlap
                pos[i] -= shift
                pos[i + 1] += shift
                moved = True
        # Fuerza elástica leve hacia el centro original para minimizar cruce de líneas
        orig = np.array([centers[i] for i in order], dtype=float)
        pos += 0.04 * (orig - pos)
        # Mantener dentro de los límites horizontales del lienzo
        for i in range(n):
            lo = x_min + 0.5 * w[i]
            hi = x_max - 0.5 * w[i]
            if pos[i] < lo:
                pos[i] = lo
            elif pos[i] > hi:
                pos[i] = hi
        if not moved:
            break

    # Barrido determinista final izquierda -> derecha y derecha -> izquierda
    for i in range(n - 1):
        min_dist = 0.5 * (w[i] + w[i + 1]) + padding
        if pos[i + 1] - pos[i] < min_dist:
            pos[i + 1] = pos[i] + min_dist
    if pos[-1] + 0.5 * w[-1] > x_max:
        pos[-1] = x_max - 0.5 * w[-1]
        for i in range(n - 2, -1, -1):
            min_dist = 0.5 * (w[i] + w[i + 1]) + padding
            if pos[i + 1] - pos[i] < min_dist:
                pos[i] = max(x_min + 0.5 * w[i], pos[i + 1] - min_dist)

    out = [0.0] * n
    for rank, orig_idx in enumerate(order):
        out[orig_idx] = float(pos[rank])
    return out


def assign_tiered_repelled_positions(items, total_len, char_bp, n_tiers=3, padding_bp=120.0):
    """
    Asigna niveles verticales (tiers) y aplica repulsión 1D en cada nivel para
    evitar superposición incluso en clústeres densos de tRNAs consecutivos.
    Devuelve una lista de tuplas (x_label, tier_idx) alineada con `items`.
    """
    if not items:
        return []
    indexed = sorted(enumerate(items), key=lambda kv: kv[1]["center"])
    tier_items = [[] for _ in range(n_tiers)]
    tier_last_right = [-1e12] * n_tiers

    # Reparto voraz por disponibilidad de espacio (o tier con mayor holgura)
    for orig_idx, it in indexed:
        w = max(char_bp * max(len(it["name"]), 3), 260.0)
        best_t = 0
        best_slack = -1e12
        for t in range(n_tiers):
            slack = (it["center"] - 0.5 * w) - (tier_last_right[t] + padding_bp)
            if slack >= 0:
                best_t = t
                best_slack = slack
                break
            if slack > best_slack:
                best_slack = slack
                best_t = t
        tier_items[best_t].append((orig_idx, it["center"], w))
        tier_last_right[best_t] = it["center"] + 0.5 * w

    results = [None] * len(items)
    for t, grp in enumerate(tier_items):
        if not grp:
            continue
        centers = [g[1] for g in grp]
        widths = [g[2] for g in grp]
        repelled = repel_labels_1d(centers, widths, 0.0, float(total_len), padding=padding_bp)
        for (orig_idx, _, _), x_lbl in zip(grp, repelled):
            results[orig_idx] = (x_lbl, t)
    return results


def draw_gene_arrow(ax, start, end, y_center, height, strand, color, total_len):
    """Dibuja una flecha direccional (o caja en features muy estrechos)."""
    w = max(1.0, float(end - start))
    head_len = min(w * 0.45, max(total_len * 0.010, 90.0))
    half_h = height / 2.0

    if w <= head_len * 1.1:
        rect = patches.Rectangle(
            (start, y_center - half_h), w, height,
            facecolor=color, edgecolor="#1a202c", linewidth=0.55, zorder=3
        )
        ax.add_patch(rect)
        return

    if strand >= 0:
        pts = [
            (start, y_center - half_h),
            (end - head_len, y_center - half_h),
            (end, y_center),
            (end - head_len, y_center + half_h),
            (start, y_center + half_h),
        ]
    else:
        pts = [
            (end, y_center - half_h),
            (start + head_len, y_center - half_h),
            (start, y_center),
            (start + head_len, y_center + half_h),
            (end, y_center + half_h),
        ]
    poly = Polygon(pts, closed=True, facecolor=color, edgecolor="#1a202c", linewidth=0.55, zorder=3)
    ax.add_patch(poly)


def render_mitos_plot(fasta_path: Path, bed_path: Path, out_prefix: Path,
                      sample_id: str = "", species: str = "", lang: str = "en"):
    rec_id, total_len = read_first_fasta_length(fasta_path)
    features = parse_bed_features(bed_path)
    if total_len <= 0:
        total_len = max((max(f["start"], f["end"]) for f in features), default=15000)

    is_es = (lang == "es")
    title_sample = sample_id or rec_id
    if species:
        main_title = (
            f"Mapa Lineal de Anotación MITOS2 — {species} ({title_sample})"
            if is_es else
            f"MITOS2 Linear Annotation Map — {species} ({title_sample})"
        )
    else:
        main_title = (
            f"Mapa Lineal de Anotación MITOS2 — {title_sample}"
            if is_es else
            f"MITOS2 Linear Annotation Map — {title_sample}"
        )

    fig, ax = plt.subplots(figsize=(18, 6.2), dpi=300)
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")

    # Coordenadas verticales (eje Y de -2.8 a +2.6)
    y_backbone = 0.0
    arrow_h = 0.48
    trna_h = 0.38

    # Línea base del cromosoma
    ax.plot([0, total_len], [y_backbone, y_backbone], color="#4a5568", linewidth=1.6, zorder=1)

    upper_items = []  # PCGs y rRNAs (etiquetas arriba)
    lower_items = []  # tRNAs (etiquetas abajo con repulsión multi-nivel estilo ggrepel)

    for f in features:
        s, e = f["start"], f["end"]
        color = SET1_COLORS[f["type"]]
        h = trna_h if f["type"] == "tRNA" else arrow_h
        if s > e:
            # Gen que cruza el origen circular
            draw_gene_arrow(ax, s, total_len, y_backbone, h, f["strand"], color, total_len)
            draw_gene_arrow(ax, 0, e, y_backbone, h, f["strand"], color, total_len)
            center = e / 2.0 if e >= (total_len - s) else (s + total_len) / 2.0
        else:
            draw_gene_arrow(ax, s, e, y_backbone, h, f["strand"], color, total_len)
            center = 0.5 * (s + e)

        item = {
            "name": f["name"],
            "center": center,
            "type": f["type"],
            "color": color,
            "strand": f["strand"],
        }
        if f["type"] == "tRNA":
            lower_items.append(item)
        else:
            upper_items.append(item)

    # Estimación de ancho por carácter en coordenadas bp para lienzo de 18 in
    char_bp_upper = total_len * 0.0072
    char_bp_lower = total_len * 0.0062

    upper_placed = assign_tiered_repelled_positions(
        upper_items, total_len, char_bp=char_bp_upper, n_tiers=2, padding_bp=total_len * 0.008
    )
    lower_placed = assign_tiered_repelled_positions(
        lower_items, total_len, char_bp=char_bp_lower, n_tiers=3, padding_bp=total_len * 0.007
    )

    # Dibujar etiquetas superiores (PCGs + rRNAs) con líneas guía
    upper_tier_y = [0.95, 1.55]
    for it, (x_lbl, tier) in zip(upper_items, upper_placed):
        y_lbl = upper_tier_y[min(tier, len(upper_tier_y) - 1)]
        y_anchor = y_backbone + arrow_h / 2.0
        y_elbow = y_anchor + 0.18
        ax.plot(
            [it["center"], it["center"], x_lbl],
            [y_anchor, y_elbow, y_lbl - 0.10],
            color="#4a5568", linewidth=0.75, alpha=0.80, zorder=2
        )
        ax.scatter([it["center"]], [y_anchor], s=8, color=it["color"], zorder=4)
        ax.text(
            x_lbl, y_lbl, it["name"],
            ha="center", va="bottom", fontsize=9.0, fontweight="bold",
            color="#1a202c", rotation=0,
            bbox=dict(boxstyle="round,pad=0.18", facecolor="#ffffff", edgecolor=it["color"], linewidth=0.9, alpha=0.95),
            zorder=5
        )

    # Dibujar etiquetas inferiores (tRNAs) con repulsión multi-nivel estilo ggrepel y líneas guía
    lower_tier_y = [-0.95, -1.55, -2.15]
    for it, (x_lbl, tier) in zip(lower_items, lower_placed):
        y_lbl = lower_tier_y[min(tier, len(lower_tier_y) - 1)]
        y_anchor = y_backbone - trna_h / 2.0
        y_elbow = y_anchor - 0.16
        ax.plot(
            [it["center"], it["center"], x_lbl],
            [y_anchor, y_elbow, y_lbl + 0.10],
            color="#4a5568", linewidth=0.70, alpha=0.75, zorder=2
        )
        ax.scatter([it["center"]], [y_anchor], s=7, color=it["color"], zorder=4)
        ax.text(
            x_lbl, y_lbl, it["name"],
            ha="center", va="top", fontsize=7.8, fontweight="bold",
            color="#1b4332", rotation=0,
            bbox=dict(boxstyle="round,pad=0.14", facecolor="#f0fff4", edgecolor=it["color"], linewidth=0.8, alpha=0.95),
            zorder=5
        )

    # Eje de escala en kb
    step_bp = 2000 if total_len >= 8000 else 1000
    ticks = np.arange(0, total_len + 1, step_bp)
    ax.set_xticks(ticks)
    ax.set_xticklabels([f"{t / 1000:.0f} kb" if t > 0 else "0" for t in ticks], fontsize=9.5, color="#2d3748")
    ax.set_xlabel("Posición en el Genoma (kb)" if is_es else "Genome Position (kb)", fontsize=10.5, fontweight="bold", color="#1a365d", labelpad=8)

    ax.set_xlim(-total_len * 0.025, total_len * 1.025)
    ax.set_ylim(-2.65, 2.25)
    ax.set_yticks([])
    for spine in ("top", "right", "left"):
        ax.spines[spine].set_visible(False)
    ax.spines["bottom"].set_color("#4a5568")
    ax.spines["bottom"].set_linewidth(1.0)

    # Leyenda Set1
    legend_handles = [
        patches.Patch(facecolor=SET1_COLORS["PCG"], edgecolor="#1a202c", label="PCG (Proteínas)" if is_es else "PCG (Protein-coding)"),
        patches.Patch(facecolor=SET1_COLORS["tRNA"], edgecolor="#1a202c", label="tRNA"),
        patches.Patch(facecolor=SET1_COLORS["rRNA"], edgecolor="#1a202c", label="rRNA"),
    ]
    ax.legend(handles=legend_handles, loc="upper right", ncol=3, frameon=True,
              facecolor="#ffffff", edgecolor="#cbd5e0", fontsize=9.2)

    wrapped_title = textwrap.fill(main_title, width=90)
    ax.set_title(wrapped_title, fontsize=13.0, fontweight="bold", color="#1a365d", pad=14)

    plt.tight_layout()
    png_out = Path(f"{out_prefix}.png")
    svg_out = Path(f"{out_prefix}.svg")
    fig.savefig(png_out, dpi=300, bbox_inches="tight", facecolor="#ffffff")
    fig.savefig(svg_out, format="svg", bbox_inches="tight", facecolor="#ffffff")
    plt.close(fig)
    print(f"[OK] Gráficos MITOS2 generados: {png_out}, {svg_out}")


def main():
    parser = argparse.ArgumentParser(description="Genera gráfico lineal MITOS2 (Set1 + etiquetas horizontales repelidas).")
    parser.add_argument("--fasta", required=True, help="Archivo FASTA del mitogenoma")
    parser.add_argument("--bed", required=True, help="Archivo result.bed de MITOS2")
    parser.add_argument("--out-prefix", required=True, help="Prefijo de salida (crea .png y .svg)")
    parser.add_argument("--sample-id", default="", help="Identificador de muestra")
    parser.add_argument("--species", default="", help="Nombre de la especie")
    parser.add_argument("--lang", default="en", choices=["en", "es"], help="Idioma (en|es)")
    args = parser.parse_args()

    render_mitos_plot(
        fasta_path=Path(args.fasta),
        bed_path=Path(args.bed),
        out_prefix=Path(args.out_prefix),
        sample_id=args.sample_id,
        species=args.species,
        lang=args.lang,
    )


if __name__ == "__main__":
    main()
