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
        try:
            import run_buscorg as rb
        except ImportError as exc:
            self.skipTest(f"Biopython not installed in host Python environment ({exc})")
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

    def test_v13_numt_filter_preserves_multigene_and_minicircles(self):
        import filter_diamond as fd
        with tempfile.TemporaryDirectory() as td:
            hits = os.path.join(td, "hits.tsv")
            out = os.path.join(td, "out.tsv")
            with open(hits, "w") as f:
                f.write("read_numt\tCOX1_ref\t20000\t500\t85.0\t200\t0\t0\t1000\t1600\t1\t200\t1e-50\t300\n")
                f.write("read_giant\tCOX1_ref\t45000\t500\t90.0\t200\t0\t0\t1000\t1600\t1\t200\t1e-50\t300\n")
                f.write("read_giant\tNAD5_ref\t45000\t500\t90.0\t200\t0\t0\t15000\t15600\t1\t200\t1e-50\t280\n")
                f.write("read_mini\tCOX1_ref\t8000\t500\t85.0\t200\t0\t0\t500\t1100\t1\t200\t1e-50\t300\n")
            old_argv = sys.argv
            try:
                sys.argv = ["filter_diamond.py", hits, "30", "30", out, "false", "true", "15000", "0.20"]
                fd.main()
            finally:
                sys.argv = old_argv
            kept = {line.split("\t")[0] for line in open(out) if line.strip()}
            self.assertNotIn("read_numt", kept)
            self.assertIn("read_giant", kept)
            self.assertIn("read_mini", kept)

    def test_v13_bam_origin_mask_merge_tbl_and_cohort_flags(self):
        import bam_continuity_audit as bca
        import merge_annotations_and_tbl as mat
        import cohort_summary as cs
        from collections import Counter

        self.assertFalse(bca.is_internal_position(50, 14000, circular=True, origin_margin=250))
        self.assertFalse(bca.is_internal_position(13900, 14000, circular=True, origin_margin=250))
        self.assertTrue(bca.is_internal_position(3650, 14000, circular=True, origin_margin=250))

        with tempfile.TemporaryDirectory() as td:
            p_gff = os.path.join(td, "mitos.gff")
            s_gff = os.path.join(td, "mf.gff")
            o_gff = os.path.join(td, "cons.gff")
            o_tbl = os.path.join(td, "ncbi.tbl")
            o_js = os.path.join(td, "sum.json")
            open(p_gff, "w").write("ctg1\tMITOS\tCDS\t100\t1600\t.\t+\t0\tName=cox1\n")
            open(s_gff, "w").write(
                "ctg1\tMF\tCDS\t110\t1590\t.\t+\t0\tName=COX1\n"
                "ctg1\tMF\tCDS\t2000\t2200\t.\t+\t0\tName=atp8\n"
            )
            res = mat.merge_annotations(p_gff, s_gff, o_gff, o_tbl, o_js)
            self.assertEqual(res["rescued_from_secondary"], 1)
            self.assertIn(">Feature ctg1", open(o_tbl).read())

        uniform = Counter({f"g{i}": 4 for i in range(12)})
        segmental = Counter({"cox1": 1, "cob": 1, "nad2": 1, "atp6": 3, "cox2": 3, "cox3": 3})
        host_like = Counter({"cox1": 1, "atp8": 1})
        self.assertIn("UNIFORM_CONCATEMER_4X", cs.classify_flags("clado_5", 58000, 20.5, 100.0, uniform, 0))
        self.assertIn("SEGMENTAL_DUPLICATION", cs.classify_flags("clado_5", 47492, 29.9, 100.0, segmental, 0))
        self.assertIn("HOST_OR_NON_NEMATODE_SUSPECT", cs.classify_flags("clado_4", 16614, 39.3, 5.8, host_like, 0))

    def test_diamond_outfmt6_tsv_header_skipping(self):
        """Asegura que --header simple ('qseqid\\t...') y comentarios '#' se omitan en filter_diamond y analyze_diamond_hits."""
        import subprocess
        with tempfile.TemporaryDirectory() as td:
            tsv = os.path.join(td, "mt_test.outfmt6.tsv")
            out_filt = os.path.join(td, "mt_test_filtrado.tsv")
            with open(tsv, "w", encoding="utf-8") as fh:
                fh.write("# DIAMOND blastx\n")
                fh.write("qseqid\tsseqid\tqlen\tslen\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore\tnident\tpositive\tppos\n")
                fh.write("read_1\tCOX1_C_elegans\t5000\t500\t88.5\t400\t40\t1\t100\t1300\t1\t400\t1e-120\t450.0\t354\t380\t95.0\n")
            res = subprocess.run(
                [sys.executable, os.path.join(BIN_DIR, "filter_diamond.py"), tsv, "30", "30", out_filt, "false"],
                capture_output=True, text=True, check=True
            )
            with open(out_filt, encoding="utf-8") as fh:
                lines = [l.strip() for l in fh if l.strip()]
            self.assertEqual(len(lines), 1)
            self.assertTrue(lines[0].startswith("read_1\t"))

    def test_plot_mitos_annotation_set1_and_repulsion(self):
        """Verifica paleta Set1 y separación sin solapamiento 1D en plot_mitos_annotation.py."""
        import importlib.util
        try:
            import matplotlib  # noqa: F401
        except ImportError:
            self.skipTest("matplotlib not installed in this container (verified in matplotlib.sif)")
        spec = importlib.util.spec_from_file_location("plot_mitos_annotation", os.path.join(BIN_DIR, "plot_mitos_annotation.py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        self.assertEqual(mod.SET1_COLORS["PCG"], "#377eb8")
        self.assertEqual(mod.SET1_COLORS["tRNA"], "#4daf4a")
        self.assertEqual(mod.SET1_COLORS["rRNA"], "#ff7f00")

        # 5 tRNAs muy pegados en 1000..1240 bp deben quedar separados >= width + padding
        centers = [1000, 1060, 1120, 1180, 1240]
        widths = [300, 300, 300, 300, 300]
        repelled = mod.repel_labels_1d(centers, widths, 0.0, 16000.0, padding=80.0)
        repelled_sorted = sorted(repelled)
        for i in range(len(repelled_sorted) - 1):
            self.assertGreaterEqual(repelled_sorted[i + 1] - repelled_sorted[i], 370.0)

    def test_partial_fetch_multimember_gzip_concatenated(self):
        """Asegura que streams gzip multi-miembro (BGZF / cat *.fq.gz) no se corten en el primer miembro."""
        import io
        import partial_fetch_and_validate as pfv

        member1 = gzip.compress(b"@m1_r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n@m1_r2\nTGCATGCATGCA\n+\nIIIIIIIIIIII\n")
        member2 = gzip.compress(b"@m2_r1\nGGGGCCCCAAAA\n+\nIIIIIIIIIIII\n@m2_r2\nTTTTAAAACCCC\n+\nIIIIIIIIIIII\n")
        member3 = gzip.compress(b"@m3_r1\nACACACACACAC\n+\nIIIIIIIIIIII\n")
        concat_gz = member1 + member2 + member3

        with tempfile.TemporaryDirectory() as td:
            out_fq = os.path.join(td, "multi.fq.gz")
            dl_b, n_reads, n_bases, fmt = pfv.sanitize_truncated_stream_to_fastq_gz(
                io.BytesIO(concat_gz), out_fq, is_gzipped=True, max_raw_bytes=0
            )
            self.assertEqual(fmt, "fastq")
            self.assertEqual(n_reads, 5)
            self.assertEqual(n_bases, 60)
            self.assertEqual(dl_b, len(concat_gz))
            self.assertTrue(pfv.verify_gzip_integrity(out_fq))

    def test_validate_inputs_rejects_empty_fastq_and_invalid_genome_size(self):
        """Asegura que validate_pipeline_inputs.py rechace FASTQs <= 100 bytes y genome_size no válido."""
        script = os.path.join(BIN_DIR, "validate_pipeline_inputs.py")
        with tempfile.TemporaryDirectory() as td:
            rep = os.path.join(td, "val_report.txt")
            dummy_db = os.path.join(td, "dummy.dmnd")
            with open(dummy_db, "wb") as fh:
                fh.write(b"0" * 16)

            tiny_fq = os.path.join(td, "tiny.fq")
            with open(tiny_fq, "w", encoding="utf-8") as fh:
                fh.write("@r1\nACGT\n+\nIIII\n")
            tsv_tiny = os.path.join(td, "tiny.tsv")
            with open(tsv_tiny, "w", encoding="utf-8") as fh:
                fh.write("especie\tclado\tproyectoSRA\tbase_datos_proteica\tfastq\tPacbio_ONT\ttipo_dato\thospedador\treferencia\tgenome_size\n")
                fh.write(f"Test sp\tclado_5\t\t{dummy_db}\t{tiny_fq}\tPacBio\thifi\t\t\t15000\n")
            res_tiny = subprocess.run(
                [sys.executable, script, "--samples", tsv_tiny, "--project-dir", td, "--output", rep],
                capture_output=True, text=True,
            )
            self.assertNotEqual(res_tiny.returncode, 0)
            self.assertIn("tiny.fq", res_tiny.stdout + res_tiny.stderr)

            good_fq = os.path.join(td, "good.fq")
            with open(good_fq, "w", encoding="utf-8") as fh:
                for i in range(5):
                    fh.write(f"@read_{i}\n{'ACGT'*20}\n+\n{'I'*80}\n")
            tsv_bad_gs = os.path.join(td, "bad_gs.tsv")
            with open(tsv_bad_gs, "w", encoding="utf-8") as fh:
                fh.write("especie\tclado\tproyectoSRA\tbase_datos_proteica\tfastq\tPacbio_ONT\ttipo_dato\thospedador\treferencia\tgenome_size\n")
                fh.write(f"Test sp\tclado_5\t\t{dummy_db}\t{good_fq}\tPacBio\thifi\t\t\t-500\n")
            res_gs = subprocess.run(
                [sys.executable, script, "--samples", tsv_bad_gs, "--project-dir", td, "--output", rep],
                capture_output=True, text=True,
            )
            self.assertNotEqual(res_gs.returncode, 0)
            self.assertIn("genome_size", res_gs.stdout + res_gs.stderr)

    def test_autocycler_gene_regex_and_cohort_provenance_flags(self):
        """Verifica regex de genes Drenale_ATP6_prot en assemble_autocycler.nf y flags de procedencia en cohort_summary.py."""
        import re
        import cohort_summary as cs

        with open(os.path.join(ROOT_DIR, "modules", "local", "assemble_autocycler.nf"), encoding="utf-8") as fh:
            ac_nf = fh.read()
        m = re.search(r"GENE_PATTERN\s*=\s*re\.compile\(r'([^']+)'", ac_nf)
        self.assertIsNotNone(m, "GENE_PATTERN not found in assemble_autocycler.nf")
        # En el bloque triple-double-quote de Nextflow, \\ se renderiza a \ en el .command.sh
        rendered_pattern = m.group(1).replace("\\\\", "\\")
        pat = re.compile(rendered_pattern, re.IGNORECASE)
        for sseqid, expected in [
            ("Drenale_ATP6_prot", "ATP6"),
            ("COX1_C_elegans", "COX1"),
            ("NAD4L_species", "NAD4L"),
            ("sp_CYTB_01", "CYTB"),
        ]:
            hit = pat.search(sseqid)
            self.assertIsNotNone(hit, f"Regex failed to match {sseqid}")
            self.assertEqual(hit.group(1).upper(), expected)

        with tempfile.TemporaryDirectory() as td:
            sdir = os.path.join(td, "clado_5", "Demo_sample")
            os.makedirs(os.path.join(sdir, "03_first_assembly"), exist_ok=True)
            os.makedirs(os.path.join(sdir, "05_polishing"), exist_ok=True)
            with open(os.path.join(sdir, "Demo_sample.fasta"), "w") as fh:
                fh.write(">ctg1\n" + ("ATGC" * 3500) + "\n")
            with open(os.path.join(sdir, "03_first_assembly", "assembly_provenance.json"), "w") as fh:
                json.dump({"provenance": "single_assembler_fallback", "detail": "flye"}, fh)
            with open(os.path.join(sdir, "05_polishing", "polishing_status.json"), "w") as fh:
                json.dump({"status": "failed_unpolished_fallback", "model": "r1041"}, fh)
            out_tsv = os.path.join(td, "cohort.tsv")
            out_md = os.path.join(td, "cohort.md")
            rows = cs.build_cohort_summary(td, out_tsv, out_md)
            self.assertEqual(len(rows), 1)
            self.assertIn("ASSEMBLY_FALLBACK(single_assembler_fallback)", rows[0]["qc_flags"])
            self.assertIn("POLISHING_FAILED_UNPOLISHED", rows[0]["qc_flags"])


if __name__ == "__main__":
    unittest.main()
