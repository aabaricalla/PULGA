#!/usr/bin/env python3
"""
bin/plot_buscorg.py
-------------------
Genera un gráfico horizontal apilado estilo BUSCO (PNG 300 DPI + SVG) a partir
de uno o más archivos *_buscorg_summary.json.
"""

import argparse
import json
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp")
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["svg.fonttype"] = "none"
import matplotlib.pyplot as plt


COLORS = {
    "S": "#56B4E9",  # Complete (single-copy)
    "D": "#3492C7",  # Complete (duplicated)
    "F": "#F0E442",  # Fragmented
    "M": "#F04442",  # Missing
}


def main():
    parser = argparse.ArgumentParser(description="Genera gráfico horizontal estilo BUSCO para BUSCOrg.")
    parser.add_argument("--summary-json", required=True, help="Archivo *_buscorg_summary.json")
    parser.add_argument("--sample-id", required=True, help="Identificador de muestra")
    parser.add_argument("--out-prefix", required=True, help="Prefijo de salida (genera .png y .svg)")
    args = parser.parse_args()

    data = json.loads(Path(args.summary_json).read_text(encoding="utf-8"))
    counts = data.get("pcg_counts", {"S": 0, "D": 0, "F": 0, "M": 0})
    n_tot = max(1, int(data.get("pcg_expected", 12)))
    lineage = data.get("lineage", "unknown")
    notation = data.get("pcg_notation", "")
    rna = data.get("rna_summary")

    pcts = {k: (counts.get(k, 0) / n_tot) * 100.0 for k in ["S", "D", "F", "M"]}

    fig, ax = plt.subplots(figsize=(9.5, 2.4), dpi=300)
    fig.patch.set_facecolor("#ffffff")
    ax.set_facecolor("#ffffff")

    left = 0.0
    labels = {
        "S": f"Complete (S): {counts.get('S', 0)}",
        "D": f"Complete (D): {counts.get('D', 0)}",
        "F": f"Fragmented (F): {counts.get('F', 0)}",
        "M": f"Missing (M): {counts.get('M', 0)}",
    }
    for k in ["S", "D", "F", "M"]:
        w = pcts[k]
        ax.barh([0], [w], left=left, height=0.48, color=COLORS[k], edgecolor="#ffffff", linewidth=0.8, label=labels[k])
        left += w

    ax.set_xlim(0, 100)
    ax.set_ylim(-0.55, 0.75)
    ax.set_yticks([0])
    ax.set_yticklabels([args.sample_id], fontsize=9.5, fontweight="bold", color="#0f223d")
    ax.set_xlabel("% of expected organellar PCGs", fontsize=9, color="#334155")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", linestyle="--", alpha=0.35)

    title = f"BUSCOrg Completeness — {lineage} | {notation}"
    if rna:
        title += f" | RNAs: rRNA {rna['rrna_found']}/{rna['rrna_expected']}, tRNA {rna['trna_found']}/{rna['trna_expected']}"
    ax.set_title(title, fontsize=9.8, fontweight="bold", color="#0f223d", pad=10)

    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.32), ncol=4, frameon=False, fontsize=8.5)
    plt.tight_layout()

    png_out = f"{args.out_prefix}_buscorg_plot.png"
    svg_out = f"{args.out_prefix}_buscorg_plot.svg"
    fig.savefig(png_out, dpi=300, bbox_inches="tight", facecolor="#ffffff")
    fig.savefig(svg_out, format="svg", bbox_inches="tight", facecolor="#ffffff")
    plt.close(fig)
    print(f"[OK] Gráficos BUSCOrg generados: {png_out}, {svg_out}")


if __name__ == "__main__":
    main()
