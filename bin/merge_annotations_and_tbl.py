#!/usr/bin/env python3
"""
bin/merge_annotations_and_tbl.py (PULGA v1.3.0)
Consenso dual de anotación (MITOS2 primario + rescate no solapante de MitoFinder)
y exportación nativa a Feature Table (.tbl) compatible con NCBI table2asn.
"""
import argparse
import json
import os
import re


def normalize_gene(name):
    low = re.sub(r"[^a-z0-9]", "", name.lower())
    aliases = {
        "co1": "cox1", "coi": "cox1", "cox1": "cox1",
        "co2": "cox2", "coii": "cox2", "cox2": "cox2",
        "co3": "cox3", "coiii": "cox3", "cox3": "cox3",
        "cytb": "cob", "cob": "cob",
        "nd1": "nad1", "nad1": "nad1", "nd2": "nad2", "nad2": "nad2",
        "nd3": "nad3", "nad3": "nad3", "nd4l": "nad4l", "nad4l": "nad4l",
        "nd4": "nad4", "nad4": "nad4", "nd5": "nad5", "nad5": "nad5",
        "nd6": "nad6", "nad6": "nad6", "atp6": "atp6", "atp8": "atp8",
        "12s": "rrns", "rrns": "rrns", "srna": "rrns", "srrna": "rrns",
        "16s": "rrnl", "rrnl": "rrnl", "lrna": "rrnl", "lrrna": "rrnl",
    }
    for k, v in aliases.items():
        if low.startswith(k):
            return v
    return low


def parse_gff(path, source_label):
    feats = []
    if not path or not os.path.exists(path):
        return feats
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            if ftype not in ("CDS", "gene", "tRNA", "rRNA"):
                continue
            m = re.search(r"(?:Name|gene)=([^;]+)", p[8])
            name = m.group(1) if m else "unknown"
            feats.append({
                "seqid": p[0],
                "source": source_label,
                "type": ftype,
                "start": int(p[3]),
                "end": int(p[4]),
                "score": p[5],
                "strand": p[6],
                "phase": p[7],
                "name": name,
                "norm": normalize_gene(name),
                "attrs": p[8],
            })
    return feats


def overlap_fraction(a, b):
    if a["seqid"] != b["seqid"]:
        return 0.0
    ov = max(0, min(a["end"], b["end"]) - max(a["start"], b["start"]) + 1)
    min_len = max(1, min(a["end"] - a["start"] + 1, b["end"] - b["start"] + 1))
    return ov / min_len


def merge_annotations(primary_gff, secondary_gff, out_gff, out_tbl, out_json, max_overlap=0.30):
    prim = parse_gff(primary_gff, "MITOS2")
    sec = parse_gff(secondary_gff, "MitoFinder_rescued")

    merged = list(prim)
    rescued = []
    for sf in sec:
        if sf["type"] == "gene":
            continue
        if any(overlap_fraction(sf, pf) > max_overlap for pf in merged):
            continue
        merged.append(sf)
        rescued.append(sf)

    merged.sort(key=lambda x: (x["seqid"], x["start"], x["end"]))

    # Write merged GFF3
    with open(out_gff, "w") as gf:
        gf.write("##gff-version 3\n")
        for ft in merged:
            gf.write(
                f"{ft['seqid']}\t{ft['source']}\t{ft['type']}\t{ft['start']}\t{ft['end']}\t"
                f"{ft['score']}\t{ft['strand']}\t{ft['phase']}\tName={ft['name']}\n"
            )

    # Write NCBI table2asn 5-column Feature Table (.tbl)
    by_seq = {}
    for ft in merged:
        by_seq.setdefault(ft["seqid"], []).append(ft)

    with open(out_tbl, "w") as tf:
        for seqid, flist in by_seq.items():
            tf.write(f">Feature {seqid}\n")
            for ft in flist:
                s, e = (ft["start"], ft["end"]) if ft["strand"] != "-" else (ft["end"], ft["start"])
                if ft["type"] in ("CDS", "gene"):
                    if ft["type"] == "gene" and any(
                        x["type"] == "CDS" and overlap_fraction(x, ft) > 0.8 for x in flist
                    ):
                        continue
                    tf.write(f"{s}\t{e}\tgene\n\t\t\tgene\t{ft['name']}\n")
                    tf.write(f"{s}\t{e}\tCDS\n\t\t\tproduct\t{ft['name']}\n")
                elif ft["type"] == "tRNA":
                    tf.write(f"{s}\t{e}\ttRNA\n\t\t\tproduct\t{ft['name']}\n")
                elif ft["type"] == "rRNA":
                    tf.write(f"{s}\t{e}\trRNA\n\t\t\tproduct\t{ft['name']}\n")

    summary = {
        "primary_features": len(prim),
        "rescued_from_secondary": len(rescued),
        "rescued_names": [r["name"] for r in rescued],
        "total_consensus_features": len(merged),
    }
    with open(out_json, "w") as jf:
        json.dump(summary, jf, indent=2)
    return summary


def main():
    p = argparse.ArgumentParser(description="PULGA v1.3.0 dual annotation consensus & NCBI .tbl exporter")
    p.add_argument("--primary-gff", required=True)
    p.add_argument("--secondary-gff", default="")
    p.add_argument("--out-gff", required=True)
    p.add_argument("--out-tbl", required=True)
    p.add_argument("--out-json", required=True)
    args = p.parse_args()

    s = merge_annotations(args.primary_gff, args.secondary_gff, args.out_gff, args.out_tbl, args.out_json)
    print(
        f"[MERGE_ANNOT] Primary={s['primary_features']}, Rescued={s['rescued_from_secondary']}, "
        f"Total={s['total_consensus_features']}"
    )


if __name__ == "__main__":
    main()
