"""
Comprehensive test suite for polyheb-audit v2.0.0.
Runs cleanly under both `pytest -v` (GitHub Actions CI) and `python -m unittest`.
"""

import json
import os
import tempfile
import unittest

import numpy as np
import pandas as pd

from polyheb_audit import (
    __version__,
    assign_ternary_7class,
    build_equalized_utr_rescue_reference,
    detect_quant_format,
    load_quantification,
    parse_gff3_utr_and_tx2gene,
    run_batch_audit,
    run_pairs_audit,
    run_triads_audit,
)
from polyheb_audit.cli import main as cli_main
from polyheb_audit.rescue import read_fasta_dict

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EX_MULTI  = os.path.join(REPO_ROOT, "examples", "demo_multiengine")
EX_RESCUE = os.path.join(REPO_ROOT, "examples", "demo_rescue")
EX_PV60   = os.path.join(REPO_ROOT, "examples", "demo_switchgrass_60pairs")
EX_WHEAT  = os.path.join(REPO_ROOT, "examples", "demo_wheat_100triads")


class TestPolyhebAuditV2(unittest.TestCase):
    def test_version(self):
        self.assertEqual(__version__, "2.0.0")

    def test_gff3_parser_utr_and_tx2gene(self):
        utr_df, tx2g = parse_gff3_utr_and_tx2gene(os.path.join(EX_MULTI, "mini.gff3"))
        self.assertEqual(len(utr_df), 24)
        self.assertIn("TX_A_01.1", tx2g)
        self.assertIn("TX_A_01.2", tx2g)
        self.assertEqual(tx2g["TX_A_01.1"], "GeneA_01")
        # Representative isoform must select longest CDS (600 bp, not 480 bp isoform .2)
        row_a1 = utr_df.set_index("gene_id").loc["GeneA_01"]
        self.assertEqual(row_a1["cds_bp"], 600)
        self.assertEqual(row_a1["utr5_bp"], 120)
        self.assertEqual(row_a1["utr3_bp"], 220)
        self.assertEqual(row_a1["utr_bp"], 340)
        # Minus-strand geneB_07 has swapped genomic left/right -> exact 5'/3' UTR recovery
        row_b7 = utr_df.set_index("gene_id").loc["GeneB_07"]
        self.assertEqual(row_b7["strand"], "-")
        self.assertEqual(row_b7["utr5_bp"], 80)
        self.assertEqual(row_b7["utr3_bp"], 140)

    def test_multiengine_autodetect_and_scaledtpm_identity(self):
        gff = os.path.join(EX_MULTI, "mini.gff3")
        expected = [
            ("S1_ctrl_salmon_quant.sf", "salmon"),
            ("S2_ctrl_kallisto_abundance.tsv", "kallisto"),
            ("S3_stress_rsem.genes.results", "rsem"),
            ("S4_stress_stringtie_abund.tab", "stringtie"),
            ("S5_stress_featurecounts.txt", "featurecounts"),
        ]
        for fname, exp_fmt in expected:
            fp = os.path.join(EX_MULTI, fname)
            self.assertEqual(detect_quant_format(fp), exp_fmt)
            qdf, meta = load_quantification(fp, fmt="auto", gff_path=gff)
            self.assertEqual(meta["detected_format"], exp_fmt)
            self.assertEqual(len(qdf), 24)
            self.assertTrue({"gene_id", "mrna_tpm", "mrna_counts", "scaled_tpm_counts"}.issubset(qdf.columns))
            # Verify exact scaledTPM scaling formula
            tot = qdf["mrna_counts"].sum()
            expected_sc = qdf["mrna_tpm"].values * (tot / 1e6)
            np.testing.assert_allclose(qdf["scaled_tpm_counts"].values, expected_sc, rtol=1e-6)

    def test_salmon_with_cds_quant_audit_and_html(self):
        with tempfile.TemporaryDirectory() as td:
            gff = os.path.join(EX_MULTI, "mini.gff3")
            utr_df, tx2g = parse_gff3_utr_and_tx2gene(gff)
            pairs = pd.read_csv(os.path.join(EX_MULTI, "demo_pairs_12.tsv"), sep="\t")
            u_mp = utr_df.set_index("gene_id")["utr_bp"].to_dict()
            pairs["utr_A_bp"] = pairs["gene_A"].map(u_mp)
            pairs["utr_B_bp"] = pairs["gene_B"].map(u_mp)

            qdf, meta = load_quantification(
                os.path.join(EX_MULTI, "S1_ctrl_salmon_quant.sf"),
                tx2gene=tx2g,
                cds_quant_path=os.path.join(EX_MULTI, "S1_ctrl_cds_quant.sf"),
            )
            summ = run_pairs_audit(pairs, qdf, td, source_meta=meta, html_report=True)
            self.assertEqual(summ["quant_format"], "salmon")
            self.assertEqual(summ["n_pairs_expressed"], 12)
            self.assertEqual(summ["n_tier2_high_utr_flagged"], 6)
            self.assertGreater(summ["mRNA_Raw_flip_highUTR_pct"], summ["mRNA_Raw_flip_lowUTR_pct"])
            self.assertIn("CDS_Raw_flip_all_pct", summ)
            self.assertTrue(os.path.exists(os.path.join(td, "audit_report.html")))
            with open(os.path.join(td, "audit_report.html"), encoding="utf-8") as fh:
                html_txt = fh.read()
            self.assertIn("polyheb-audit v2.0.0", html_txt)
            self.assertIn("data:image/png;base64,", html_txt)

    def test_ternary_7class_tie_breaking_and_triad_demo(self):
        # Exact boundary point between Balanced (1/3,1/3,1/3) and D_suppressed (0.5,0.5,0) -> (5/12, 5/12, 2/12)
        cls = assign_ternary_7class(np.array([5/12, 0.9, 0.05]), np.array([5/12, 0.05, 0.475]), np.array([2/12, 0.05, 0.475]))
        self.assertEqual(cls[0], "Balanced")
        self.assertEqual(cls[1], "A_dominant")
        self.assertEqual(cls[2], "A_suppressed")

        with tempfile.TemporaryDirectory() as td:
            tdf = pd.read_csv(os.path.join(EX_WHEAT, "demo_wheat_triads.tsv"), sep="\t")
            summ = run_triads_audit(tdf, td, html_report=True)
            self.assertEqual(summ["n_triads_expressed"], 100)
            self.assertEqual(summ["n_tier2_high_utr_flagged"], 50)
            self.assertTrue(os.path.exists(os.path.join(td, "triad_7x7_confusion.tsv")))
            self.assertTrue(os.path.exists(os.path.join(td, "audit_report.html")))

    def test_batch_samplesheet_multiengine_and_deseq2_export(self):
        with tempfile.TemporaryDirectory() as td:
            ss_df = pd.read_csv(os.path.join(EX_MULTI, "samplesheet_multiengine.tsv"), sep="\t")
            pairs_df = pd.read_csv(os.path.join(EX_MULTI, "demo_pairs_12.tsv"), sep="\t")
            summ = run_batch_audit(
                samplesheet_df=ss_df,
                pairs_df=pairs_df,
                outdir=td,
                base_dir=EX_MULTI,
                gff_path=os.path.join(EX_MULTI, "mini.gff3"),
                html_report=True,
            )
            self.assertEqual(summ["n_samples"], 5)
            self.assertEqual(set(summ["quant_formats_detected"]), {"salmon", "kallisto", "rsem", "stringtie", "featurecounts"})
            self.assertEqual(summ["deseq2_genes_exported"], 24)
            # Verify DESeq2-ready integer matrices
            gmat = pd.read_csv(os.path.join(td, "deseq2_scaledTPM_gene_counts.tsv"), sep="\t", index_col=0)
            self.assertEqual(gmat.shape, (24, 5))
            pmat = pd.read_csv(os.path.join(td, "paired_homoeolog_scaledTPM_counts.tsv"), sep="\t", index_col=0)
            self.assertEqual(pmat.shape, (12, 10))
            self.assertTrue(os.path.exists(os.path.join(td, "audit_report.html")))

    def test_tier2_equalized_utr_rescue_reference(self):
        with tempfile.TemporaryDirectory() as td:
            pairs = pd.read_csv(os.path.join(EX_RESCUE, "rescue_pairs.tsv"), sep="\t")
            summ = build_equalized_utr_rescue_reference(
                loci_df=pairs,
                mrna_fa_path=os.path.join(EX_RESCUE, "demo_mrna.fa"),
                cds_fa_path=os.path.join(EX_RESCUE, "demo_cds.fa"),
                outdir=td,
                utr_cutoff=0.50,
                html_report=True,
            )
            self.assertEqual(summ["n_matched_both"], 12)
            self.assertEqual(summ["n_rescued_equalized"], 6)
            self.assertEqual(summ["n_kept_tier1_full"], 6)
            self.assertGreater(summ["tier2_mean_abs_dUTR_before"], 1.5)
            self.assertEqual(summ["tier2_mean_abs_dUTR_after"], 0.0)

            orig_mrna = read_fasta_dict(os.path.join(EX_RESCUE, "demo_mrna.fa"))
            orig_cds  = read_fasta_dict(os.path.join(EX_RESCUE, "demo_cds.fa"))
            resc_fa   = read_fasta_dict(os.path.join(td, "rescued_transcriptome.fa"))

            # Tier-1 pair (PAIR_01) must remain 100% untouched
            self.assertEqual(resc_fa["GeneA_01"], orig_mrna["GeneA_01"])
            self.assertEqual(resc_fa["GeneB_01"], orig_mrna["GeneB_01"])

            # Tier-2 pair (PAIR_07: u5A=450, u3A=1450 vs u5B=80, u3B=140) -> both equalized to 600+80+140 = 820 bp
            self.assertEqual(len(resc_fa["GeneA_07"]), 820)
            self.assertEqual(len(resc_fa["GeneB_07"]), 820)
            # Exact CDS must remain intact inside rescued transcript!
            self.assertIn(orig_cds["GeneA_07"], resc_fa["GeneA_07"])
            self.assertIn(orig_cds["GeneB_07"], resc_fa["GeneB_07"])
            self.assertTrue(os.path.exists(os.path.join(td, "audit_report.html")))

    def test_cli_all_four_demos(self):
        with tempfile.TemporaryDirectory() as td:
            for flag, sub in [
                ("--demo", "d1"),
                ("--demo-triads", "d2"),
                ("--demo-batch", "d3"),
                ("--demo-rescue", "d4"),
            ]:
                outd = os.path.join(td, sub)
                cli_main([flag, "--outdir", outd])
                self.assertTrue(os.path.exists(os.path.join(outd, "audit_report.html")))


if __name__ == "__main__":
    unittest.main()
