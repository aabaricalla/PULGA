#!/usr/bin/env python3
"""
tests/test_core_pipeline_scripts.py
Automated unit tests covering core bioinformatics algorithms and regression fixes
identified during the EGM Goldfish full-codebase audit.
"""
import gzip
import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
BIN_DIR = os.path.join(ROOT_DIR, "bin")
sys.path.insert(0, BIN_DIR)

import compare_annotations_all as caa
import compare_assembly_to_ref as catr
import convert_to_fastq as ctf
import download_reference_mitogenome as drm
import filter_assembly_contigs as fac
import circularize as circ
import check_gene_order as cgo
import correct_homopolymer_frameshifts as chf


class TestCorePipelineFixes(unittest.TestCase):
    def test_normalize_clade_does_not_match_c_of_clado(self):
        self.assertEqual(drm.normalize_clade("Clado 1"), "1")
        self.assertEqual(drm.normalize_clade("clado_2"), "2")
        self.assertEqual(drm.normalize_clade("Clado 3"), "3")
        self.assertEqual(drm.normalize_clade("Clado IV"), "4")
        self.assertEqual(drm.normalize_clade("clado_5"), "5")
        self.assertEqual(drm.normalize_clade("Clado C"), "C")
        self.assertEqual(drm.normalize_clade("clado_C"), "C")
        self.assertEqual(drm.normalize_clade("C"), "C")
        self.assertIsNone(drm.normalize_clade(""))

    def test_filter_assembly_normalize_gene_name_and_id(self):
        self.assertEqual(fac.normalize_gene_name("ND4L_NC_001328"), "ND4L")
        self.assertEqual(fac.normalize_gene_name("NAD4L_prot"), "ND4L")
        self.assertEqual(fac.normalize_gene_name("COII_species"), "COX2")
        self.assertEqual(fac.normalize_gene_name("COIII_species"), "COX3")
        self.assertEqual(fac.normalize_gene_name("COI_species"), "COX1")
        # Accession containing A6/A8 should not override actual gene prefix
        self.assertEqual(fac.normalize_gene_name("COX1_ACC_A6_A8"), "COX1")
        # normalize_id must not strip leading 's' from scaffold_1 / seq_1
        self.assertEqual(fac.normalize_id("scaffold_1"), "scaffold_1")
        self.assertEqual(fac.normalize_id("seq_2"), "seq_2")
        self.assertEqual(fac.normalize_id("contig_3"), "3")
        self.assertEqual(fac.normalize_id("s_4"), "4")

    def test_compare_annotations_all_trnd_rrnl_isoacceptors(self):
        # trnD must NOT be misclassified as CDS due to 'ND'
        self.assertEqual(caa.normalize_canon_key("trnD(gtc)", "tRNA"), "trnD")
        self.assertEqual(caa.normalize_canon_key("tRNA-Asp", "tRNA"), "trnD")
        # 16S / large subunit must NOT collapse into rrnS
        self.assertEqual(caa.normalize_canon_key("16S ribosomal RNA", "rRNA"), "rrnL")
        self.assertEqual(caa.normalize_canon_key("rrnL", "rRNA"), "rrnL")
        self.assertEqual(caa.normalize_canon_key("12S ribosomal RNA", "rRNA"), "rrnS")
        self.assertEqual(caa.normalize_canon_key("rrnS", "rRNA"), "rrnS")
        # Isoacceptors L1(CUN)/L2(UUR) and S1(AGN)/S2(UCN)
        self.assertEqual(caa.normalize_canon_key("tRNA-Leu", "tRNA", "codon recognized: CUN"), "trnL1")
        self.assertEqual(caa.normalize_canon_key("tRNA-Leu", "tRNA", "codon recognized: UUR"), "trnL2")
        self.assertEqual(caa.normalize_canon_key("trnL1(tag)", "tRNA"), "trnL1")
        self.assertEqual(caa.normalize_canon_key("trnL2(taa)", "tRNA"), "trnL2")
        self.assertEqual(caa.normalize_canon_key("tRNA-Ser", "tRNA", "codon recognized: AGN"), "trnS1")
        self.assertEqual(caa.normalize_canon_key("tRNA-Ser", "tRNA", "codon recognized: UCN"), "trnS2")
        # Origin-wrapping GenBank join length
        s, e, ln = caa._gb_location_span("join(13500..13794,1..200)")
        self.assertEqual(s, 13500)
        self.assertEqual(e, 200)
        self.assertEqual(ln, 295 + 200)

    def test_convert_to_fastq_zero_byte_filter_emits_empty_fastq(self):
        script = os.path.join(BIN_DIR, "convert_to_fastq.py")
        with tempfile.TemporaryDirectory() as td:
            in_fq = os.path.join(td, "in.fq.gz")
            empty_tsv = os.path.join(td, "empty.tsv")
            out_fq = os.path.join(td, "out.fq.gz")
            with gzip.open(in_fq, "wt") as f:
                f.write("@read1\nACGTACGT\n+\nIIIIIIII\n")
            open(empty_tsv, "w").close()
            subprocess.check_call([sys.executable, script, in_fq, out_fq, empty_tsv])
            with gzip.open(out_fq, "rt") as f:
                self.assertEqual(f.read(), "")

    def test_get_n50_overlap_clamping(self):
        script = os.path.join(BIN_DIR, "get_n50_overlap.py")
        with tempfile.TemporaryDirectory() as td:
            # Ultra-long HiFi reads (15 kb) must clamp to 10000
            long_fq = os.path.join(td, "long.fq")
            with open(long_fq, "w") as f:
                f.write("@r1\n" + ("A" * 15000) + "\n+\n" + ("I" * 15000) + "\n")
            out_long = subprocess.check_output([sys.executable, script, long_fq, "3800"], text=True).strip()
            self.assertEqual(int(out_long), 10000)

            # Short reads (600 bp) must clamp to 1000, NOT inflate to 3800
            short_fq = os.path.join(td, "short.fq")
            with open(short_fq, "w") as f:
                f.write("@r1\n" + ("A" * 600) + "\n+\n" + ("I" * 600) + "\n")
            out_short = subprocess.check_output([sys.executable, script, short_fq, "3800"], text=True).strip()
            self.assertEqual(int(out_short), 1000)

    def test_compare_assembly_to_ref_md_case_insensitive_and_identity(self):
        diffs = catr.parse_md_tag("10a5^tc3G2")
        self.assertEqual(diffs, [("mismatch", 10, "A"), ("deletion", 16, "TC"), ("mismatch", 21, "G")])
        al = {
            "qname": "c1", "rname": "ref1", "pos": 1, "cigar": "10M2I10M",
            "strand": "+", "md": "10A9", "nm": 3
        }
        stats = catr.analyze_cigar_and_md(al)
        self.assertEqual(len(stats["snps"]), 1)
        self.assertEqual(stats["insertions_bp"], 2)
        self.assertTrue(stats["has_md"])

    def test_circularize_gfa_oriented_and_paf_diagonal_rejection(self):
        with tempfile.TemporaryDirectory() as td:
            # Hairpin s1+ -> s1- and linear rc pair A+->B+, B-->A- must NOT be circular
            gfa = os.path.join(td, "linear.gfa")
            with open(gfa, "w") as f:
                f.write("H\tVN:Z:1.0\nS\ts1\tACGT\nS\ts2\tTGCA\nL\ts1\t+\ts1\t-\t0M\nL\ts1\t+\ts2\t+\t0M\nL\ts2\t-\ts1\t-\t0M\n")
            is_c, _ = circ.parse_gfa_for_circularity(gfa)
            self.assertFalse(is_c)

            # Shifted main diagonal PAF (0..14999 vs 1..15000) must NOT trigger circularity
            paf = os.path.join(td, "diag.paf")
            with open(paf, "w") as f:
                f.write("c1\t15000\t0\t14999\t+\tc1\t15000\t1\t15000\t14990\t14999\t60\n")
            cc, _ = fac.parse_minimap2_paf_circularity(paf)
            self.assertEqual(cc, {})

            # True terminal overlap (0..500 vs 14500..15000) MUST trigger circularity
            paf_ok = os.path.join(td, "circ.paf")
            with open(paf_ok, "w") as f:
                f.write("c1\t15000\t0\t500\t+\tc1\t15000\t14500\t15000\t495\t500\t60\n")
            cc2, _ = fac.parse_minimap2_paf_circularity(paf_ok)
            self.assertIn("c1", cc2)

    def test_correct_homopolymer_reverse_complement_helper(self):
        self.assertEqual(chf.reverse_complement("A"), "T")
        self.assertEqual(chf.reverse_complement("G"), "C")
        # Parse candidate CDS preserves chrom and deduplicates gene+CDS
        with tempfile.TemporaryDirectory() as td:
            gff = os.path.join(td, "test.gff")
            with open(gff, "w") as f:
                f.write("contig_1\tMITOS\tgene\t1\t300\t.\t+\t.\tName=cox1\n")
                f.write("contig_1\tMITOS\tCDS\t1\t300\t.\t+\t0\tName=cox1\n")
                f.write("contig_2\tMITOS\tgene\t10\t200\t.\t-\t.\tName=nad1\n")
            ivs = chf.parse_candidate_cds_regions(gff)
            self.assertEqual(len(ivs), 2)
            self.assertEqual(ivs[0]["chrom"], "contig_1")
            self.assertEqual(ivs[1]["chrom"], "contig_2")

    def test_check_gene_order_exact_symbol_match(self):
        self.assertEqual(cgo.normalize_gene_symbol("trnF(gaa)"), "TRNF")
        self.assertEqual(cgo.normalize_gene_symbol("tRNA-Phe"), "TRNF")
        self.assertEqual(cgo.normalize_gene_symbol("cox1"), "COX1")

    def test_rotate_and_shift_unipartite_trnf_and_multipartite_untouched(self):
        try:
            import rotate_and_shift as ras
        except ImportError:
            self.skipTest("Biopython not installed in host Python environment")

        # Unipartite: find trnF(gaa) when target is trnF
        feats = [
            {"chrom": "c1", "start": 100, "end": 160, "name": "cox1", "score": "0", "strand": "+"},
            {"chrom": "c1", "start": 500, "end": 560, "name": "trnF(gaa)", "score": "0", "strand": "+"},
        ]
        found = ras.find_target_gene(feats, "trnF")
        self.assertEqual(found["name"], "trnF(gaa)")

        # Multipartite GFF rotation: contig_2 must NOT be rotated or renamed
        with tempfile.TemporaryDirectory() as td:
            gff_in = os.path.join(td, "in.gff")
            gff_out = os.path.join(td, "out.gff")
            with open(gff_in, "w") as f:
                f.write("contig_1\tMITOS\ttRNA\t501\t560\t.\t+\t.\tName=trnF(gaa)\n")
                f.write("contig_2\tMITOS\tgene\t200\t400\t.\t+\t.\tName=cox2\n")
            ras.rotate_gff(gff_in, gff_out, target_chrom="contig_1", new_chrom=None,
                           seq_len=1000, rotate_start=500, reverse_comp=False,
                           is_multipartite=True, did_rotate=True)
            with open(gff_out) as f:
                lines = [l.strip() for l in f if l.strip()]
            self.assertEqual(lines[0].split("\t")[0], "contig_1")
            self.assertEqual(lines[0].split("\t")[3], "1")
            self.assertEqual(lines[0].split("\t")[4], "60")
            # contig_2 untouched!
            self.assertEqual(lines[1], "contig_2\tMITOS\tgene\t200\t400\t.\t+\t.\tName=cox2")

    def test_partial_fetch_truncated_gzip_sanitization(self):
        import gzip, io
        import partial_fetch_and_validate as pfv

        # Crear un FASTQ.gz de 10 lecturas y truncarlo en un punto intermedio
        raw_fq = "".join(f"@read_{i}\n{'ACGT'*25}\n+\n{'I'*100}\n" for i in range(10))
        gz_bytes = gzip.compress(raw_fq.encode("utf-8"))
        # Truncar al 65% de los bytes comprimidos (corte abrupto de stream gzip)
        truncated = gz_bytes[: int(len(gz_bytes) * 0.65)]
        with tempfile.TemporaryDirectory() as td:
            out_fq = os.path.join(td, "sanitized.fq.gz")
            dl_b, n_reads, n_bases, fmt = pfv.sanitize_truncated_stream_to_fastq_gz(
                io.BytesIO(truncated), out_fq, is_gzipped=True, max_raw_bytes=len(truncated)
            )
            self.assertEqual(fmt, "fastq")
            self.assertGreater(n_reads, 0)
            self.assertEqual(n_bases, n_reads * 100)
            self.assertTrue(pfv.verify_gzip_integrity(out_fq))
            with gzip.open(out_fq, "rt") as fh:
                lines = [l.rstrip("\n") for l in fh]
            self.assertEqual(len(lines), n_reads * 4)

    def test_buscorg_classification_and_lineage_resolution(self):
        import run_buscorg as rb
        from pathlib import Path

        profiles_dir = Path(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))) / "resources" / "buscorg_profiles"
        self.assertEqual(rb.resolve_lineage_profile("auto", "clado_5", profiles_dir).name, "nematoda_mt_12.json")
        self.assertEqual(rb.resolve_lineage_profile("auto", "clado_1", profiles_dir).name, "metazoa_mt_13.json")

        profile = {
            "min_complete_cov": 0.80,
            "min_fragment_cov": 0.20,
            "pcgs": {
                "cox1": {"median_len": 500},
                "cob": {"median_len": 350},
                "nad1": {"median_len": 300},
                "nad2": {"median_len": 280},
            },
        }
        meta_map = {
            "annot|p1": {"orig_id": "p1", "source": "annotated", "length_aa": 500, "internal_stops": 0},
            "annot|p2a": {"orig_id": "p2a", "source": "annotated", "length_aa": 350, "internal_stops": 0},
            "annot|p2b": {"orig_id": "p2b", "source": "annotated", "length_aa": 345, "internal_stops": 0},
            "6frame|c1|fwd1|0-450": {"orig_id": "c1", "source": "6frame", "length_aa": 150, "internal_stops": 0},
        }
        d_hits = {
            "cox1": [{"qid": "annot|p1", "cov": 0.98, "evalue": 1e-120, "bitscore": 700, "pident": 95}],
            "cob": [
                {"qid": "annot|p2a", "cov": 0.95, "evalue": 1e-90, "bitscore": 500, "pident": 90},
                {"qid": "annot|p2b", "cov": 0.92, "evalue": 1e-85, "bitscore": 480, "pident": 88},
            ],
            "nad1": [{"qid": "6frame|c1|fwd1|0-450", "cov": 0.50, "evalue": 1e-20, "bitscore": 120, "pident": 70}],
        }
        h_hits = {
            "cox1": [{"qid": "annot|p1", "cov": 0.97, "evalue": 1e-110, "bitscore": 650}],
            "cob": [
                {"qid": "annot|p2a", "cov": 0.94, "evalue": 1e-80, "bitscore": 460},
                {"qid": "annot|p2b", "cov": 0.90, "evalue": 1e-75, "bitscore": 440},
            ],
        }
        counts, per_gene = rb.classify_pcgs(profile, meta_map, d_hits, h_hits)
        self.assertEqual(counts, {"S": 1, "D": 1, "F": 1, "M": 1})
        self.assertEqual(rb.format_busco_string(counts, 4), "C:50.0%[S:25.0%,D:25.0%],F:25.0%,M:25.0%,n:4")

    def test_update_diamond_db_buscorg_gate_and_dedup(self):
        import update_diamond_db as udd
        from pathlib import Path

        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            tsv = tdp / "sample_buscorg_per_gene.tsv"
            faa = tdp / "sample_peptides.fasta"
            tsv.write_text(
                "gene\tcategory\tstatus\tsource\tevidence\tprotein_id\tlength_aa\tref_median_aa\tcoverage_pct\tdiamond_evalue\thmm_evalue\tinternal_stops\tcopies\n"
                "cox1\tPCG\tS\tannotated\tDIAMOND+HMM\tp_cox1\t50\t50\t100.0\t1e-50\t1e-40\t0\t1\n"
                "nad1\tPCG\tF\tannotated\tDIAMOND+HMM\tp_nad1\t20\t50\t40.0\t1e-10\t1e-8\t0\t1\n"
                "cob\tPCG\tS\tannotated\tDIAMOND+HMM\tp_cob_stop\t50\t50\t100.0\t1e-40\t1e-30\t1\t1\n",
                encoding="utf-8",
            )
            faa.write_text(
                ">p_cox1\n" + "M" * 50 + "\n"
                ">p_nad1\n" + "A" * 20 + "\n"
                ">p_cob_stop\n" + ("L" * 20 + "*" + "L" * 29) + "\n",
                encoding="utf-8",
            )
            accepted, rejected = udd.filter_buscorg_complete(tsv, faa)
            self.assertEqual(len(accepted), 1)
            self.assertEqual(accepted[0]["gene"], "cox1")
            self.assertEqual(len(rejected), 2)


if __name__ == "__main__":
    unittest.main()
