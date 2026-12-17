"""
Core Two-Tier Polyploid Auditing Engines (v2.0.0):
  1. run_pairs_audit  : Allotetraploid / pairwise subgenome HEB auditor
  2. run_triads_audit : Allohexaploid 1:1:1 A-B-D triad 7-class ternary auditor
  3. run_batch_audit  : Multi-sample --samplesheet batch auditor + DESeq2 scaledTPM matrix export
"""

import json
import os
import time
import tracemalloc
from typing import Dict, Optional

import numpy as np
import pandas as pd
from scipy import stats

from .io_parsers import load_quantification, load_tx2gene, parse_gff3_utr_and_tx2gene
from .report_html import generate_html_report

WHEAT_7_CENTROIDS = {
    "Balanced":     np.array([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0]),
    "A_dominant":   np.array([1.0, 0.0, 0.0]),
    "B_dominant":   np.array([0.0, 1.0, 0.0]),
    "D_dominant":   np.array([0.0, 0.0, 1.0]),
    "A_suppressed": np.array([0.0, 0.5, 0.5]),
    "B_suppressed": np.array([0.5, 0.0, 0.5]),
    "D_suppressed": np.array([0.5, 0.5, 0.0]),
}
CLS7_ORDER = ["Balanced", "A_dominant", "B_dominant", "D_dominant", "A_suppressed", "B_suppressed", "D_suppressed"]


def classify_heb(log2_ratio: np.ndarray, cutoff: float = 1.0) -> np.ndarray:
    return np.where(log2_ratio >= cutoff, "SubA_dom", np.where(log2_ratio <= -cutoff, "SubB_dom", "Balanced"))


def assign_ternary_7class(a: np.ndarray, b: np.ndarray, d: np.ndarray, tie_tol: float = 1e-5) -> np.ndarray:
    """Vectorized nearest-centroid assignment to the 7 canonical wheat ternary categories."""
    coords = np.column_stack([a, b, d])
    c_names = list(WHEAT_7_CENTROIDS.keys())
    c_mat = np.vstack([WHEAT_7_CENTROIDS[k] for k in c_names])
    dists = np.linalg.norm(coords[:, None, :] - c_mat[None, :, :], axis=2)
    min_d = np.min(dists, axis=1)
    idx = np.argmin(dists, axis=1)
    idx = np.where((dists[:, 0] - min_d) <= tie_tol, 0, idx)
    return np.array([c_names[i] for i in idx], dtype=object)


def _fisher_flip_p(low_disc: np.ndarray, high_disc: np.ndarray) -> Optional[float]:
    if len(low_disc) == 0 or len(high_disc) == 0:
        return None
    hi_f = int(np.sum(high_disc))
    hi_c = int(len(high_disc) - hi_f)
    lo_f = int(np.sum(low_disc))
    lo_c = int(len(low_disc) - lo_f)
    _, pval = stats.fisher_exact([[hi_f, hi_c], [lo_f, lo_c]])
    return float(f"{pval:.3e}")


def run_pairs_audit(
    pairs_df: pd.DataFrame,
    quant_df: pd.DataFrame,
    outdir: str,
    heb_cutoff: float = 1.0,
    utr_cutoff: float = 0.50,
    min_tpm_sum: float = 10.0,
    pseudocount_tpm: float = 0.5,
    pseudocount_raw: float = 1.0,
    html_report: bool = True,
    source_meta: Optional[dict] = None,
) -> dict:
    """Core Two-Tier Polyploid Pairwise HEB Audit engine."""
    t0 = time.perf_counter()
    tracemalloc.start()
    os.makedirs(outdir, exist_ok=True)

    for col in ("pair_id", "gene_A", "gene_B", "utr_A_bp", "utr_B_bp"):
        if col not in pairs_df.columns:
            raise ValueError(f"pairs table missing required column: {col}")
    for col in ("gene_id", "mrna_tpm", "mrna_counts"):
        if col not in quant_df.columns:
            raise ValueError(f"quant table missing required column: {col}")

    q = quant_df.copy().set_index("gene_id")
    if "scaled_tpm_counts" not in q.columns:
        total_mrna_counts = max(float(q["mrna_counts"].sum()), 1.0)
        q["scaled_tpm_counts"] = q["mrna_tpm"].astype(float) * (total_mrna_counts / 1e6)
    has_cds = "cds_counts" in q.columns

    df = pairs_df.copy()
    df["dUTR_log2"] = np.log2((df["utr_A_bp"].astype(float) + 100.0) / (df["utr_B_bp"].astype(float) + 100.0))
    df["abs_dUTR"] = df["dUTR_log2"].abs()
    df["UTR_Tier"] = np.where(
        df["abs_dUTR"] >= utr_cutoff,
        f"Tier2_HighRisk (|dUTR|>={utr_cutoff:.2f})",
        np.where(df["abs_dUTR"] < 0.25, "Tier1_LowUTR (<0.25)", "Tier1_Moderate (0.25-0.50)"),
    )

    mp_tpm = q["mrna_tpm"].to_dict()
    mp_st  = q["scaled_tpm_counts"].to_dict()
    mp_raw = q["mrna_counts"].to_dict()
    mp_cds = q["cds_counts"].to_dict() if has_cds else {}

    df["tpm_A"] = df["gene_A"].map(lambda g: float(mp_tpm.get(g, 0.0)))
    df["tpm_B"] = df["gene_B"].map(lambda g: float(mp_tpm.get(g, 0.0)))
    df["scaledTPM_A"] = df["gene_A"].map(lambda g: float(mp_st.get(g, 0.0)))
    df["scaledTPM_B"] = df["gene_B"].map(lambda g: float(mp_st.get(g, 0.0)))
    df["mrna_raw_A"] = df["gene_A"].map(lambda g: float(mp_raw.get(g, 0.0)))
    df["mrna_raw_B"] = df["gene_B"].map(lambda g: float(mp_raw.get(g, 0.0)))

    df["expressed"] = (df["tpm_A"] + df["tpm_B"]) >= min_tpm_sum
    df["HEB_scaledTPM"] = np.log2((df["tpm_A"] + pseudocount_tpm) / (df["tpm_B"] + pseudocount_tpm))
    df["HEB_mRNA_Raw"]  = np.log2((df["mrna_raw_A"] + pseudocount_raw) / (df["mrna_raw_B"] + pseudocount_raw))
    df["Call_scaledTPM"] = classify_heb(df["HEB_scaledTPM"].values, heb_cutoff)
    df["Call_mRNA_Raw"]  = classify_heb(df["HEB_mRNA_Raw"].values, heb_cutoff)
    df["DualMetric_Discordant"] = df["Call_scaledTPM"] != df["Call_mRNA_Raw"]

    if has_cds:
        df["cds_raw_A"] = df["gene_A"].map(lambda g: float(mp_cds.get(g, 0.0)))
        df["cds_raw_B"] = df["gene_B"].map(lambda g: float(mp_cds.get(g, 0.0)))
        df["HEB_CDS_Raw"] = np.log2((df["cds_raw_A"] + pseudocount_raw) / (df["cds_raw_B"] + pseudocount_raw))
        df["Call_CDS_Raw"] = classify_heb(df["HEB_CDS_Raw"].values, heb_cutoff)
        df["CDS_Trunc_Discordant"] = df["Call_scaledTPM"] != df["Call_CDS_Raw"]

    df["Audit_Action"] = np.where(
        ~df["expressed"],
        "Filtered_LowExpr",
        np.where(
            (df["abs_dUTR"] >= utr_cutoff) & df["DualMetric_Discordant"],
            "FLAG_HIGH_RISK_DUAL_TRAP (Run --rescue-ref or verify UTR via Iso-Seq/ONT)",
            np.where(
                df["abs_dUTR"] >= utr_cutoff,
                "FLAG_TIER2_HIGH_UTR (Report dual-metric sensitivity)",
                "PASS_TIER1_SAFE (Use tximport scaledTPM)",
            ),
        ),
    )

    exp = df[df["expressed"]].copy()
    low_m  = exp["abs_dUTR"] < 0.25
    high_m = exp["abs_dUTR"] >= utr_cutoff

    def safe_pct(mask, col):
        return round(float(exp.loc[mask, col].mean() * 100.0), 2) if mask.sum() > 0 else None

    rho_bias = float(stats.spearmanr(exp["HEB_mRNA_Raw"] - exp["HEB_scaledTPM"], exp["dUTR_log2"])[0]) if len(exp) >= 5 else np.nan
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    summary = {
        "mode": "pairs",
        "version": "2.0.0",
        "quant_format": (source_meta or {}).get("detected_format", "generic"),
        "n_pairs_total": int(len(df)),
        "n_pairs_expressed": int(len(exp)),
        "n_tier1_low_utr": int(low_m.sum()),
        "n_tier2_high_utr_flagged": int(high_m.sum()),
        "pct_tier2_flagged": round(float(high_m.mean() * 100.0), 2) if len(exp) else 0.0,
        "heb_cutoff_log2": heb_cutoff,
        "utr_cutoff_log2": utr_cutoff,
        "mRNA_Raw_flip_all_pct": safe_pct(exp["expressed"], "DualMetric_Discordant"),
        "mRNA_Raw_flip_lowUTR_pct": safe_pct(low_m, "DualMetric_Discordant"),
        "mRNA_Raw_flip_highUTR_pct": safe_pct(high_m, "DualMetric_Discordant"),
        "mRNA_Raw_fisher_p": _fisher_flip_p(exp.loc[low_m, "DualMetric_Discordant"].values, exp.loc[high_m, "DualMetric_Discordant"].values),
        "mRNA_Raw_bias_vs_dUTR_spearman": round(rho_bias, 4) if np.isfinite(rho_bias) else None,
        "n_dual_trap_critical_flags": int((exp["Audit_Action"].str.startswith("FLAG_HIGH_RISK")).sum()),
        "runtime_seconds": round(time.perf_counter() - t0, 3),
        "peak_python_memory_mb": round(peak_bytes / (1024 * 1024), 2),
    }
    if has_cds:
        summary["CDS_Raw_flip_all_pct"] = safe_pct(exp["expressed"], "CDS_Trunc_Discordant")
        summary["CDS_Raw_flip_lowUTR_pct"] = safe_pct(low_m, "CDS_Trunc_Discordant")
        summary["CDS_Raw_flip_highUTR_pct"] = safe_pct(high_m, "CDS_Trunc_Discordant")
        summary["CDS_Raw_fisher_p"] = _fisher_flip_p(exp.loc[low_m, "CDS_Trunc_Discordant"].values, exp.loc[high_m, "CDS_Trunc_Discordant"].values)

    df.to_csv(os.path.join(outdir, "audit_report.tsv"), sep="\t", index=False)
    with open(os.path.join(outdir, "audit_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    plot_fp = os.path.join(outdir, "audit_diagnostic_plot.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.6, 4.6))
        diff = exp["HEB_mRNA_Raw"] - exp["HEB_scaledTPM"]
        t2 = exp["abs_dUTR"] >= utr_cutoff
        ax.scatter(exp.loc[~t2, "dUTR_log2"], diff.loc[~t2], s=26, color="#56B4E9", alpha=0.8, label=f"Tier-1 Safe (n={(~t2).sum():,})")
        ax.scatter(exp.loc[t2, "dUTR_log2"], diff.loc[t2], s=36, color="#D55E00", edgecolor="#222222", lw=0.4, alpha=0.9, label=f"Tier-2 Flagged |dUTR|>={utr_cutoff} (n={t2.sum():,})")
        ax.axhline(0, color="#444444", lw=0.8, ls="--")
        ax.axvline(utr_cutoff, color="#D55E00", lw=0.8, ls=":")
        ax.axvline(-utr_cutoff, color="#D55E00", lw=0.8, ls=":")
        ax.set_xlabel("Annotated UTR Asymmetry dUTR (log2)")
        ax.set_ylabel("Raw-Count HEB Bias (HEB_mRNA_Raw - HEB_scaledTPM)")
        ax.set_title(f"polyheb-audit Pairwise Diagnostic (rho = {summary['mRNA_Raw_bias_vs_dUTR_spearman']})")
        ax.legend(frameon=False, fontsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, ls="--", alpha=0.3)
        fig.savefig(plot_fp, bbox_inches="tight", dpi=200)
        plt.close(fig)
    except Exception:
        plot_fp = ""

    if html_report:
        generate_html_report(
            out_html=os.path.join(outdir, "audit_report.html"),
            title="Pairwise Subgenome HEB Audit",
            mode="pairs",
            summary=summary,
            table_df=df,
            plot_paths=[("Raw-Count HEB Distortion vs. Annotated dUTR", plot_fp)] if plot_fp else [],
        )

    return summary


def run_triads_audit(
    triads_df: pd.DataFrame,
    outdir: str,
    quant_df: Optional[pd.DataFrame] = None,
    utr_cutoff: float = 0.50,
    min_tpm_sum: float = 1.5,
    html_report: bool = True,
    source_meta: Optional[dict] = None,
) -> dict:
    """Hexaploid 1:1:1 A-B-D Triad Auditor (Ramirez-Gonzalez et al., Science 2018 7-class ternary geometry)."""
    t0 = time.perf_counter()
    tracemalloc.start()
    os.makedirs(outdir, exist_ok=True)

    df = triads_df.copy()
    if "triad_id" not in df.columns:
        df["triad_id"] = [f"Triad_{i+1:05d}" for i in range(len(df))]

    if "max_abs_utr_asym" not in df.columns:
        for c in ("utr_A_bp", "utr_B_bp", "utr_D_bp"):
            if c not in df.columns:
                raise ValueError(f"triads table requires max_abs_utr_asym or utr_A_bp/utr_B_bp/utr_D_bp (missing {c})")
        uA = df["utr_A_bp"].astype(float) + 100.0
        uB = df["utr_B_bp"].astype(float) + 100.0
        uD = df["utr_D_bp"].astype(float) + 100.0
        df["utr_asym_AB"] = np.log2(uA / uB)
        df["utr_asym_AD"] = np.log2(uA / uD)
        df["utr_asym_BD"] = np.log2(uB / uD)
        df["max_abs_utr_asym"] = np.maximum.reduce([df["utr_asym_AB"].abs(), df["utr_asym_AD"].abs(), df["utr_asym_BD"].abs()])

    if quant_df is not None:
        q = quant_df.copy().set_index("gene_id")
        mp_tpm = q["mrna_tpm"].astype(float).to_dict()
        mp_raw = q["mrna_counts"].astype(float).to_dict()
        tA = np.array([mp_tpm.get(g, 0.0) for g in df["gene_A"]], dtype=float)
        tB = np.array([mp_tpm.get(g, 0.0) for g in df["gene_B"]], dtype=float)
        tD = np.array([mp_tpm.get(g, 0.0) for g in df["gene_D"]], dtype=float)
        tS = tA + tB + tD
        df["cdna_tpm_sum"] = tS
        safe_tS = np.where(tS > 0, tS, 1.0)
        df["cdna_tpm_a"], df["cdna_tpm_b"], df["cdna_tpm_d"] = tA / safe_tS, tB / safe_tS, tD / safe_tS

        rA = np.array([mp_raw.get(g, 0.0) for g in df["gene_A"]], dtype=float)
        rB = np.array([mp_raw.get(g, 0.0) for g in df["gene_B"]], dtype=float)
        rD = np.array([mp_raw.get(g, 0.0) for g in df["gene_D"]], dtype=float)
        rS = np.where((rA + rB + rD) > 0, rA + rB + rD, 1.0)
        df["cdna_raw_a"], df["cdna_raw_b"], df["cdna_raw_d"] = rA / rS, rB / rS, rD / rS

        if "cds_counts" in q.columns:
            mp_cds = q["cds_counts"].astype(float).to_dict()
            cA = np.array([mp_cds.get(g, 0.0) for g in df["gene_A"]], dtype=float)
            cB = np.array([mp_cds.get(g, 0.0) for g in df["gene_B"]], dtype=float)
            cD = np.array([mp_cds.get(g, 0.0) for g in df["gene_D"]], dtype=float)
            cS = np.where((cA + cB + cD) > 0, cA + cB + cD, 1.0)
            df["cds_raw_a"], df["cds_raw_b"], df["cds_raw_d"] = cA / cS, cB / cS, cD / cS

    has_cds = all(c in df.columns for c in ("cds_raw_a", "cds_raw_b", "cds_raw_d"))
    df["expressed"] = df["cdna_tpm_sum"].astype(float) >= min_tpm_sum

    df["Ref_cls7"] = assign_ternary_7class(df["cdna_tpm_a"].values, df["cdna_tpm_b"].values, df["cdna_tpm_d"].values)
    df["cDNA_Raw_cls7"] = assign_ternary_7class(df["cdna_raw_a"].values, df["cdna_raw_b"].values, df["cdna_raw_d"].values)
    df["shift_cDNA_Raw"] = np.sqrt(
        (df["cdna_raw_a"] - df["cdna_tpm_a"]) ** 2
        + (df["cdna_raw_b"] - df["cdna_tpm_b"]) ** 2
        + (df["cdna_raw_d"] - df["cdna_tpm_d"]) ** 2
    )
    df["cDNA_Raw_Mismatch"] = df["Ref_cls7"] != df["cDNA_Raw_cls7"]

    if has_cds:
        df["CDS_Raw_cls7"] = assign_ternary_7class(df["cds_raw_a"].values, df["cds_raw_b"].values, df["cds_raw_d"].values)
        df["shift_CDS_Raw"] = np.sqrt(
            (df["cds_raw_a"] - df["cdna_tpm_a"]) ** 2
            + (df["cds_raw_b"] - df["cdna_tpm_b"]) ** 2
            + (df["cds_raw_d"] - df["cdna_tpm_d"]) ** 2
        )
        df["CDS_Raw_Mismatch"] = df["Ref_cls7"] != df["CDS_Raw_cls7"]

    df["UTR_Tier"] = np.where(
        df["max_abs_utr_asym"] >= utr_cutoff,
        f"Tier2_HighRisk (max|dUTR|>={utr_cutoff:.2f})",
        np.where(df["max_abs_utr_asym"] < 0.25, "Tier1_LowUTR (<0.25)", "Tier1_Moderate (0.25-0.50)"),
    )
    df["Audit_Action"] = np.where(
        ~df["expressed"],
        "Filtered_LowExpr",
        np.where(
            (df["max_abs_utr_asym"] >= utr_cutoff) & df["cDNA_Raw_Mismatch"],
            "FLAG_HIGH_RISK_TRIAD_SHIFT (Run --rescue-ref or verify UTR via Iso-Seq/ONT)",
            np.where(
                df["max_abs_utr_asym"] >= utr_cutoff,
                "FLAG_TIER2_HIGH_UTR_TRIAD (Report dual-metric sensitivity)",
                "PASS_TIER1_SAFE (Use tximport scaledTPM / Full cDNA TPM)",
            ),
        ),
    )

    exp = df[df["expressed"]].copy()
    low_m = exp["max_abs_utr_asym"] < 0.25
    hi_m  = exp["max_abs_utr_asym"] >= utr_cutoff

    def bal_fp_pct(sub_df, cls_col):
        bal = sub_df[sub_df["Ref_cls7"] == "Balanced"]
        return round(float((bal[cls_col] != "Balanced").mean() * 100.0), 2) if len(bal) > 0 else None

    target_col = "CDS_Raw_cls7" if has_cds else "cDNA_Raw_cls7"
    cm = pd.crosstab(exp["Ref_cls7"], exp[target_col]).reindex(index=CLS7_ORDER, columns=CLS7_ORDER, fill_value=0)
    cm.index.name = "Ref_Full_cDNA_TPM"
    cm.to_csv(os.path.join(outdir, "triad_7x7_confusion.tsv"), sep="\t")

    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()

    summary = {
        "mode": "triads",
        "version": "2.0.0",
        "quant_format": (source_meta or {}).get("detected_format", "precomputed_triads"),
        "n_triads_total": int(len(df)),
        "n_triads_expressed": int(len(exp)),
        "n_tier1_low_utr": int(low_m.sum()),
        "n_tier2_high_utr_flagged": int(hi_m.sum()),
        "pct_tier2_flagged": round(float(hi_m.mean() * 100.0), 2) if len(exp) else 0.0,
        "utr_cutoff_log2": utr_cutoff,
        "cDNA_Raw_7Class_Mismatch_All_Pct": round(float(exp["cDNA_Raw_Mismatch"].mean() * 100.0), 2),
        "cDNA_Raw_7Class_Mismatch_LowUTR_Pct": round(float(exp.loc[low_m, "cDNA_Raw_Mismatch"].mean() * 100.0), 2) if low_m.sum() else None,
        "cDNA_Raw_7Class_Mismatch_HighUTR_Pct": round(float(exp.loc[hi_m, "cDNA_Raw_Mismatch"].mean() * 100.0), 2) if hi_m.sum() else None,
        "cDNA_Raw_fisher_p": _fisher_flip_p(exp.loc[low_m, "cDNA_Raw_Mismatch"].values, exp.loc[hi_m, "cDNA_Raw_Mismatch"].values),
        "cDNA_Raw_Mean_Ternary_Shift": round(float(exp["shift_cDNA_Raw"].mean()), 4),
        "cDNA_Raw_Balanced_FalsePolarization_All_Pct": bal_fp_pct(exp, "cDNA_Raw_cls7"),
        "cDNA_Raw_Balanced_FalsePolarization_HighUTR_Pct": bal_fp_pct(exp.loc[hi_m], "cDNA_Raw_cls7"),
        "runtime_seconds": round(time.perf_counter() - t0, 3),
        "peak_python_memory_mb": round(peak_bytes / (1024 * 1024), 2),
    }
    if has_cds:
        summary["CDS_Raw_7Class_Mismatch_All_Pct"] = round(float(exp["CDS_Raw_Mismatch"].mean() * 100.0), 2)
        summary["CDS_Raw_7Class_Mismatch_LowUTR_Pct"] = round(float(exp.loc[low_m, "CDS_Raw_Mismatch"].mean() * 100.0), 2) if low_m.sum() else None
        summary["CDS_Raw_7Class_Mismatch_HighUTR_Pct"] = round(float(exp.loc[hi_m, "CDS_Raw_Mismatch"].mean() * 100.0), 2) if hi_m.sum() else None
        summary["CDS_Raw_fisher_p"] = _fisher_flip_p(exp.loc[low_m, "CDS_Raw_Mismatch"].values, exp.loc[hi_m, "CDS_Raw_Mismatch"].values)
        summary["CDS_Raw_Mean_Ternary_Shift"] = round(float(exp["shift_CDS_Raw"].mean()), 4)
        summary["CDS_Raw_Balanced_FalsePolarization_All_Pct"] = bal_fp_pct(exp, "CDS_Raw_cls7")
        summary["CDS_Raw_Balanced_FalsePolarization_HighUTR_Pct"] = bal_fp_pct(exp.loc[hi_m], "CDS_Raw_cls7")

    df.to_csv(os.path.join(outdir, "triad_audit_report.tsv"), sep="\t", index=False)
    with open(os.path.join(outdir, "audit_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    plot_fp = os.path.join(outdir, "triad_diagnostic_plot.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(6.6, 4.6))
        t2 = exp["max_abs_utr_asym"] >= utr_cutoff
        y_col = "shift_CDS_Raw" if has_cds else "shift_cDNA_Raw"
        ax.scatter(exp.loc[~t2, "max_abs_utr_asym"], exp.loc[~t2, y_col], s=10, color="#56B4E9", alpha=0.45, rasterized=True, label=f"Tier-1 Safe (n={(~t2).sum():,})")
        ax.scatter(exp.loc[t2, "max_abs_utr_asym"], exp.loc[t2, y_col], s=12, color="#D55E00", alpha=0.55, rasterized=True, label=f"Tier-2 Flagged max|dUTR|>={utr_cutoff} (n={t2.sum():,})")
        ax.axvline(utr_cutoff, color="#D55E00", lw=1.0, ls=":")
        ax.set_xlabel("Triad Maximum UTR Asymmetry max|dUTR| (log2)")
        ax.set_ylabel("Euclidean Ternary Shift Distance")
        ax.set_title(f"polyheb-audit Hexaploid Triad Diagnostic (n = {len(exp):,})")
        ax.legend(frameon=False, fontsize=8, markerscale=1.8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, ls="--", alpha=0.3)
        fig.savefig(plot_fp, bbox_inches="tight", dpi=200)
        plt.close(fig)
    except Exception:
        plot_fp = ""

    if html_report:
        generate_html_report(
            out_html=os.path.join(outdir, "audit_report.html"),
            title="Hexaploid Triad 7-Class Ternary Audit",
            mode="triads",
            summary=summary,
            table_df=df,
            plot_paths=[("Triad Euclidean Ternary Shift vs. max|dUTR|", plot_fp)] if plot_fp else [],
        )

    return summary


def run_batch_audit(
    samplesheet_df: pd.DataFrame,
    pairs_df: pd.DataFrame,
    outdir: str,
    base_dir: str = ".",
    gff_path: Optional[str] = None,
    tx2gene: Optional[Dict[str, str]] = None,
    tx2gene_path: Optional[str] = None,
    heb_cutoff: float = 1.0,
    utr_cutoff: float = 0.50,
    min_tpm_sum: float = 10.0,
    html_report: bool = True,
) -> dict:
    """
    Multi-sample batch auditor (--samplesheet) for complete polyploid experiments.
    Exports DESeq2-ready scaledTPM gene count matrix, paired homoeolog count matrix,
    per-sample audit summary, cross-sample locus risk table, diagnostic plot, and HTML report.
    """
    t0 = time.perf_counter()
    os.makedirs(outdir, exist_ok=True)
    per_sample_dir = os.path.join(outdir, "per_sample")
    os.makedirs(per_sample_dir, exist_ok=True)

    for col in ("sample_id", "condition", "quant_path"):
        if col not in samplesheet_df.columns:
            raise ValueError(f"samplesheet missing required column: {col}")

    t2g = dict(tx2gene) if tx2gene else None
    if t2g is None and tx2gene_path:
        t2g = load_tx2gene(tx2gene_path)
    if ("utr_A_bp" not in pairs_df.columns or "utr_B_bp" not in pairs_df.columns) or (t2g is None and gff_path):
        if gff_path:
            utr_df, gff_t2g = parse_gff3_utr_and_tx2gene(gff_path)
            if t2g is None:
                t2g = gff_t2g
            if "utr_A_bp" not in pairs_df.columns or "utr_B_bp" not in pairs_df.columns:
                u_mp = utr_df.set_index("gene_id")["utr_bp"].to_dict()
                pairs_df = pairs_df.copy()
                pairs_df["utr_A_bp"] = pairs_df["gene_A"].map(lambda g: u_mp.get(g, 0))
                pairs_df["utr_B_bp"] = pairs_df["gene_B"].map(lambda g: u_mp.get(g, 0))

    gene_scaled_cols = {}
    paired_kn_cols = {}
    sample_summaries = []
    locus_expr_cnt = np.zeros(len(pairs_df), dtype=int)
    locus_disc_cnt = np.zeros(len(pairs_df), dtype=int)
    heb_sc_mat = []
    heb_raw_mat = []

    def resolve_path(p_val: str) -> str:
        if pd.isna(p_val) or not str(p_val).strip():
            return ""
        ps = str(p_val).strip()
        return ps if os.path.isabs(ps) or os.path.exists(ps) else os.path.join(base_dir, ps)

    for _, srow in samplesheet_df.iterrows():
        sid = str(srow["sample_id"]).strip()
        cond = str(srow["condition"]).strip()
        qpath = resolve_path(srow["quant_path"])
        qfmt = str(srow["quant_format"]).strip() if "quant_format" in samplesheet_df.columns and pd.notna(srow["quant_format"]) else "auto"
        cpath = resolve_path(srow["cds_quant_path"]) if "cds_quant_path" in samplesheet_df.columns else ""
        cfmt = str(srow["cds_format"]).strip() if "cds_format" in samplesheet_df.columns and pd.notna(srow["cds_format"]) else "auto"

        qdf, qmeta = load_quantification(qpath, fmt=qfmt, tx2gene=t2g, cds_quant_path=cpath or None, cds_fmt=cfmt)
        s_out = os.path.join(per_sample_dir, sid)
        s_sum = run_pairs_audit(
            pairs_df=pairs_df,
            quant_df=qdf,
            outdir=s_out,
            heb_cutoff=heb_cutoff,
            utr_cutoff=utr_cutoff,
            min_tpm_sum=min_tpm_sum,
            html_report=False,
            source_meta=qmeta,
        )
        s_sum["sample_id"] = sid
        s_sum["condition"] = cond
        sample_summaries.append(s_sum)

        gene_scaled_cols[sid] = qdf.set_index("gene_id")["scaled_tpm_counts"]
        s_rep = pd.read_csv(os.path.join(s_out, "audit_report.tsv"), sep="\t")
        paired_kn_cols[f"{sid}_SubA"] = np.round(s_rep["scaledTPM_A"].values).astype(int)
        paired_kn_cols[f"{sid}_SubB"] = np.round(s_rep["scaledTPM_B"].values).astype(int)
        locus_expr_cnt += s_rep["expressed"].astype(bool).values.astype(int)
        locus_disc_cnt += (s_rep["expressed"].astype(bool) & s_rep["DualMetric_Discordant"].astype(bool)).values.astype(int)
        heb_sc_mat.append(s_rep["HEB_scaledTPM"].values)
        heb_raw_mat.append(s_rep["HEB_mRNA_Raw"].values)

    df_gene_mat = pd.DataFrame(gene_scaled_cols).fillna(0.0).round().astype(int)
    df_gene_mat.index.name = "gene_id"
    df_gene_mat.to_csv(os.path.join(outdir, "deseq2_scaledTPM_gene_counts.tsv"), sep="\t")

    samplesheet_df[["sample_id", "condition"]].to_csv(os.path.join(outdir, "deseq2_coldata.tsv"), sep="\t", index=False)

    df_paired_mat = pd.DataFrame(paired_kn_cols, index=pairs_df["pair_id"].values)
    df_paired_mat.index.name = "pair_id"
    df_paired_mat.to_csv(os.path.join(outdir, "paired_homoeolog_scaledTPM_counts.tsv"), sep="\t")

    df_ssum = pd.DataFrame(sample_summaries)
    df_ssum.to_csv(os.path.join(outdir, "batch_per_sample_summary.tsv"), sep="\t", index=False)

    dutr = np.log2((pairs_df["utr_A_bp"].astype(float).values + 100.0) / (pairs_df["utr_B_bp"].astype(float).values + 100.0))
    abs_dutr = np.abs(dutr)
    disc_frac = np.where(locus_expr_cnt > 0, locus_disc_cnt / np.maximum(locus_expr_cnt, 1), 0.0)

    df_locus = pd.DataFrame({
        "pair_id": pairs_df["pair_id"].values,
        "gene_A": pairs_df["gene_A"].values,
        "gene_B": pairs_df["gene_B"].values,
        "dUTR_log2": np.round(dutr, 4),
        "Mean_HEB_scaledTPM": np.round(np.mean(heb_sc_mat, axis=0), 4),
        "Mean_HEB_mRNA_Raw": np.round(np.mean(heb_raw_mat, axis=0), 4),
        "Samples_Expressed": locus_expr_cnt,
        "Samples_Discordant": locus_disc_cnt,
        "Discordance_Rate_Pct": np.round(disc_frac * 100.0, 1),
        "UTR_Tier": np.where(abs_dutr >= utr_cutoff, f"Tier2_HighRisk (|dUTR|>={utr_cutoff:.2f})", "Tier1_Safe"),
        "Batch_Risk_Class": np.where(
            locus_expr_cnt == 0,
            "Filtered_LowExpr",
            np.where(
                (abs_dutr >= utr_cutoff) & (disc_frac >= 0.50),
                "RECURRENT_HIGH_RISK_DUAL_TRAP (Rescue Recommended)",
                np.where(abs_dutr >= utr_cutoff, "FLAG_TIER2_HIGH_UTR", "PASS_TIER1_SAFE"),
            ),
        ),
    })
    df_locus.to_csv(os.path.join(outdir, "batch_locus_risk_summary.tsv"), sep="\t", index=False)

    summary = {
        "mode": "batch",
        "version": "2.0.0",
        "n_samples": int(len(samplesheet_df)),
        "conditions": sorted(samplesheet_df["condition"].astype(str).unique().tolist()),
        "quant_formats_detected": sorted(df_ssum["quant_format"].astype(str).unique().tolist()),
        "n_loci_total": int(len(pairs_df)),
        "mean_expressed_loci": round(float(df_ssum["n_pairs_expressed"].mean()), 1),
        "mean_pct_tier2_flagged": round(float(df_ssum["pct_tier2_flagged"].mean()), 2),
        "mean_mRNA_Raw_flip_lowUTR_pct": round(float(df_ssum["mRNA_Raw_flip_lowUTR_pct"].mean()), 2),
        "mean_mRNA_Raw_flip_highUTR_pct": round(float(df_ssum["mRNA_Raw_flip_highUTR_pct"].mean()), 2),
        "mean_bias_vs_dUTR_rho": round(float(df_ssum["mRNA_Raw_bias_vs_dUTR_spearman"].mean()), 4),
        "n_recurrent_dual_trap_loci": int((df_locus["Batch_Risk_Class"].str.startswith("RECURRENT")).sum()),
        "deseq2_genes_exported": int(len(df_gene_mat)),
        "runtime_seconds": round(time.perf_counter() - t0, 3),
    }
    with open(os.path.join(outdir, "batch_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    plot_fp = os.path.join(outdir, "batch_diagnostic_plot.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(7.2, 4.4))
        x = np.arange(len(df_ssum)); w = 0.35
        ax.bar(x - w / 2, df_ssum["mRNA_Raw_flip_lowUTR_pct"], width=w, color="#56B4E9", edgecolor="white", label="Low-UTR (<0.25) Flip (%)")
        ax.bar(x + w / 2, df_ssum["mRNA_Raw_flip_highUTR_pct"], width=w, color="#D55E00", edgecolor="white", label=f"High-UTR (>={utr_cutoff}) Flip (%)")
        for i, r in df_ssum.iterrows():
            ax.text(i + w / 2, r["mRNA_Raw_flip_highUTR_pct"] + 0.8, f"{r['mRNA_Raw_flip_highUTR_pct']:.1f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color="#9E2A00")
        ax.set_xticks(x)
        ax.set_xticklabels([f"{r['sample_id']}\n({r['quant_format']})" for _, r in df_ssum.iterrows()], fontsize=7.6)
        ax.set_ylim(0, max(float(df_ssum["mRNA_Raw_flip_highUTR_pct"].max()) * 1.25, 10.0))
        ax.set_ylabel("Raw-Count HEB Flip Rate vs. scaledTPM (%)")
        ax.set_title("Batch Multi-Sample UTR-Asymmetry Audit")
        ax.legend(frameon=False, fontsize=8)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(axis="y", ls="--", alpha=0.3)
        fig.savefig(plot_fp, bbox_inches="tight", dpi=200)
        plt.close(fig)
    except Exception:
        plot_fp = ""

    if html_report:
        generate_html_report(
            out_html=os.path.join(outdir, "audit_report.html"),
            title="Multi-Sample Batch Audit & DESeq2 scaledTPM Export",
            mode="batch",
            summary=summary,
            table_df=df_locus,
            plot_paths=[("Per-Sample Low- vs. High-UTR HEB Flip Surge", plot_fp)] if plot_fp else [],
        )

    return summary
