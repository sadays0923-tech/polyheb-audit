"""
Command-line interface for polyheb-audit v2.0.0.
"""

import argparse
import json
import os
import pandas as pd

from . import __version__
from .core import run_batch_audit, run_pairs_audit, run_triads_audit
from .io_parsers import SUPPORTED_FORMATS, load_quantification, parse_gff3_utr_and_tx2gene
from .rescue import build_equalized_utr_rescue_reference


def _find_examples_dir() -> str:
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in [
        os.path.join(os.path.dirname(here), "examples"),
        os.path.join(here, "examples"),
        os.path.join(os.getcwd(), "examples"),
    ]:
        if os.path.isdir(cand):
            return cand
    raise FileNotFoundError("Could not locate bundled examples/ directory.")


def _read_table(path: str) -> pd.DataFrame:
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep)


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="polyheb-audit",
        description=(
            "polyheb-audit v2.0.0: Two-Tier UTR-Asymmetry & Feature-Space Auditor for "
            "Polyploid RNA-Seq (Salmon / kallisto / RSEM / StringTie / featureCounts)"
        ),
    )
    p.add_argument("--version", action="version", version=f"polyheb-audit {__version__}")

    p.add_argument("--demo", action="store_true", help="Run bundled 60-pair switchgrass demo (<1 s)")
    p.add_argument("--demo-triads", action="store_true", help="Run bundled 100-triad real bread wheat demo (<1 s)")
    p.add_argument("--demo-batch", action="store_true", help="Run bundled 5-sample multi-engine batch demo (<2 s)")
    p.add_argument("--demo-rescue", action="store_true", help="Run bundled Tier-2 Equalized-UTR rescue demo (<1 s)")

    p.add_argument("--pairs", help="Pairwise mode: TSV/CSV with pair_id, gene_A, gene_B [, utr_A_bp, utr_B_bp]")
    p.add_argument("--triads", help="Hexaploid triad mode: TSV/CSV with gene_A, gene_B, gene_D and coords or UTR lengths")
    p.add_argument("--samplesheet", help="Batch mode: TSV/CSV with sample_id, condition, quant_path [, quant_format, cds_quant_path]")
    p.add_argument("--rescue-ref", action="store_true", help="Build Tier-2 Equalized-UTR Shared-Window rescue transcriptome FASTA")

    p.add_argument("--quant", help="Quantification file (Salmon quant.sf, kallisto abundance.tsv, RSEM, StringTie, featureCounts, or generic)")
    p.add_argument("--quant-format", default="auto", choices=SUPPORTED_FORMATS, help="Quantification engine format (default: auto)")
    p.add_argument("--cds-quant", help="Optional Primary CDS quantification file to audit CDS truncation distortion")
    p.add_argument("--cds-format", default="auto", choices=SUPPORTED_FORMATS, help="Primary CDS quantification format (default: auto)")
    p.add_argument("--tx2gene", help="Optional 2-column transcript-to-gene TSV/CSV (for Salmon/kallisto transcript aggregation)")
    p.add_argument("--gff", help="Optional GFF3/GTF (.gz supported) to extract UTR lengths and tx2gene automatically")

    p.add_argument("--mrna-fa", help="Full-length mRNA/cDNA FASTA (.fa/.gz) for --rescue-ref")
    p.add_argument("--cds-fa", help="Primary CDS FASTA (.fa/.gz) for --rescue-ref")
    p.add_argument("--rescue-all", action="store_true", help="Equalize UTRs for all loci instead of only Tier-2 (|dUTR| >= cutoff)")

    p.add_argument("--heb-cutoff", type=float, default=1.0, help="Pairwise HEB |log2FC| cutoff (default: 1.0)")
    p.add_argument("--utr-cutoff", type=float, default=0.50, help="Tier-2 High-UTR |dUTR| flag threshold (default: 0.50)")
    p.add_argument("--min-tpm-sum", type=float, default=None, help="Minimum summed TPM (default: 10.0 for pairs/batch, 1.5 for triads)")
    p.add_argument("--no-html", action="store_true", help="Disable interactive audit_report.html generation")
    p.add_argument("--outdir", default="polyheb_audit_out", help="Output directory (default: polyheb_audit_out)")
    return p


def main(argv=None):
    p = build_parser()
    args = p.parse_args(argv)
    make_html = not args.no_html

    if args.demo:
        ex = os.path.join(_find_examples_dir(), "demo_switchgrass_60pairs")
        pairs_df = _read_table(os.path.join(ex, "demo_pairs.tsv"))
        quant_df, qmeta = load_quantification(os.path.join(ex, "demo_quant.tsv"), fmt="generic")
        summary = run_pairs_audit(
            pairs_df, quant_df, args.outdir,
            heb_cutoff=args.heb_cutoff, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 10.0,
            html_report=make_html, source_meta=qmeta,
        )

    elif args.demo_triads:
        ex = os.path.join(_find_examples_dir(), "demo_wheat_100triads")
        triads_df = _read_table(os.path.join(ex, "demo_wheat_triads.tsv"))
        summary = run_triads_audit(
            triads_df, args.outdir, quant_df=None, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 1.5,
            html_report=make_html,
        )

    elif args.demo_batch:
        ex = os.path.join(_find_examples_dir(), "demo_multiengine")
        ss_df = _read_table(os.path.join(ex, "samplesheet_multiengine.tsv"))
        pairs_df = _read_table(os.path.join(ex, "demo_pairs_12.tsv"))
        summary = run_batch_audit(
            samplesheet_df=ss_df, pairs_df=pairs_df, outdir=args.outdir,
            base_dir=ex, gff_path=os.path.join(ex, "mini.gff3"),
            heb_cutoff=args.heb_cutoff, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 10.0,
            html_report=make_html,
        )

    elif args.demo_rescue:
        ex = os.path.join(_find_examples_dir(), "demo_rescue")
        pairs_df = _read_table(os.path.join(ex, "rescue_pairs.tsv"))
        summary = build_equalized_utr_rescue_reference(
            loci_df=pairs_df,
            mrna_fa_path=os.path.join(ex, "demo_mrna.fa"),
            cds_fa_path=os.path.join(ex, "demo_cds.fa"),
            outdir=args.outdir,
            utr_cutoff=args.utr_cutoff,
            rescue_all=args.rescue_all,
            html_report=make_html,
        )

    elif args.rescue_ref:
        loci_path = args.pairs or args.triads
        if not loci_path or not args.mrna_fa or not args.cds_fa:
            p.error("--rescue-ref requires (--pairs or --triads), --mrna-fa, and --cds-fa.")
        loci_df = _read_table(loci_path)
        summary = build_equalized_utr_rescue_reference(
            loci_df=loci_df, mrna_fa_path=args.mrna_fa, cds_fa_path=args.cds_fa,
            outdir=args.outdir, utr_cutoff=args.utr_cutoff, rescue_all=args.rescue_all,
            html_report=make_html,
        )

    elif args.samplesheet:
        if not args.pairs:
            p.error("Batch mode (--samplesheet) requires --pairs.")
        ss_df = _read_table(args.samplesheet)
        pairs_df = _read_table(args.pairs)
        summary = run_batch_audit(
            samplesheet_df=ss_df, pairs_df=pairs_df, outdir=args.outdir,
            base_dir=os.path.dirname(os.path.abspath(args.samplesheet)),
            gff_path=args.gff, tx2gene_path=args.tx2gene,
            heb_cutoff=args.heb_cutoff, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 10.0,
            html_report=make_html,
        )

    elif args.triads:
        triads_df = _read_table(args.triads)
        quant_df, qmeta = (None, None)
        if args.quant:
            quant_df, qmeta = load_quantification(
                args.quant, fmt=args.quant_format,
                tx2gene_path=args.tx2gene, gff_path=args.gff,
                cds_quant_path=args.cds_quant, cds_fmt=args.cds_format,
            )
        if "max_abs_utr_asym" not in triads_df.columns and "utr_A_bp" not in triads_df.columns:
            if not args.gff:
                p.error("Triads table lacks max_abs_utr_asym and utr_A/B/D_bp; supply --gff.")
            utr_df, _ = parse_gff3_utr_and_tx2gene(args.gff)
            utr_mp = utr_df.set_index("gene_id")["utr_bp"].to_dict()
            for sub in ("A", "B", "D"):
                triads_df[f"utr_{sub}_bp"] = triads_df[f"gene_{sub}"].map(lambda g: utr_mp.get(g, 0))
        summary = run_triads_audit(
            triads_df, args.outdir, quant_df=quant_df, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 1.5,
            html_report=make_html, source_meta=qmeta,
        )

    elif args.pairs:
        if not args.quant:
            p.error("Pairwise mode (--pairs) requires --quant.")
        pairs_df = _read_table(args.pairs)
        utr_df_cached, gff_t2g = (None, None)
        if args.gff:
            utr_df_cached, gff_t2g = parse_gff3_utr_and_tx2gene(args.gff)
        if "utr_A_bp" not in pairs_df.columns or "utr_B_bp" not in pairs_df.columns:
            if utr_df_cached is None:
                p.error("Pairs table lacks utr_A_bp/utr_B_bp; supply --gff.")
            utr_mp = utr_df_cached.set_index("gene_id")["utr_bp"].to_dict()
            pairs_df["utr_A_bp"] = pairs_df["gene_A"].map(lambda g: utr_mp.get(g, 0))
            pairs_df["utr_B_bp"] = pairs_df["gene_B"].map(lambda g: utr_mp.get(g, 0))
        quant_df, qmeta = load_quantification(
            args.quant, fmt=args.quant_format,
            tx2gene=gff_t2g if not args.tx2gene else None,
            tx2gene_path=args.tx2gene,
            cds_quant_path=args.cds_quant, cds_fmt=args.cds_format,
        )
        summary = run_pairs_audit(
            pairs_df, quant_df, args.outdir,
            heb_cutoff=args.heb_cutoff, utr_cutoff=args.utr_cutoff,
            min_tpm_sum=args.min_tpm_sum if args.min_tpm_sum is not None else 10.0,
            html_report=make_html, source_meta=qmeta,
        )

    else:
        p.error("Specify --demo, --demo-triads, --demo-batch, --demo-rescue, --pairs, --triads, --samplesheet, or --rescue-ref.")

    print("=== polyheb-audit v2.0.0 Summary ===")
    print(json.dumps(summary, indent=2))
    print(f"Outputs written to: {os.path.abspath(args.outdir)}")


if __name__ == "__main__":
    main()
