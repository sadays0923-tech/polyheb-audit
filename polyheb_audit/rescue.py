"""
Tier-2 Equalized-UTR Shared-Window Rescue Reference Builder (polyheb-audit v2.0.0).

Mitigates Trap 2 (expression-linked unilateral UTR annotation truncation) by trimming
annotated 5'- and 3'-UTRs of Tier-2 high-asymmetry homoeologs (|dUTR| >= utr_cutoff)
to their shared minimum annotated window [min(u5), min(u3)] around the CDS, restoring
|dUTR| = 0.0 while keeping Tier-1 safe loci (|dUTR| < utr_cutoff) at full mRNA length.
"""

import json
import os
import re
import time
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

from .io_parsers import open_text
from .report_html import generate_html_report


def read_fasta_dict(fa_path: str, strip_gene_tag: bool = True) -> Dict[str, str]:
    """Read FASTA (.fa/.fna/.gz) into dict mapping gene_id -> longest uppercase sequence."""
    seqs: Dict[str, str] = {}
    cur_id: Optional[str] = None
    chunks = []

    def _commit():
        nonlocal cur_id, chunks
        if cur_id is not None and chunks:
            s = "".join(chunks).upper()
            if cur_id not in seqs or len(s) > len(seqs[cur_id]):
                seqs[cur_id] = s
        cur_id = None
        chunks = []

    with open_text(fa_path) as fin:
        for line in fin:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                _commit()
                hdr = line[1:]
                gid = None
                if strip_gene_tag:
                    mg = re.search(r"\[gene=([^\]]+)\]", hdr)
                    if mg:
                        gid = mg.group(1).strip()
                    else:
                        mg2 = re.search(r"\((LOC\d+|[A-Za-z0-9_.-]+)\),\s*mRNA", hdr)
                        if mg2:
                            gid = mg2.group(1).strip()
                cur_id = gid if gid else hdr.split()[0]
            else:
                chunks.append(line)
    _commit()
    return seqs


def _locate_cds_in_mrna(mrna_seq: str, cds_seq: str) -> Optional[Tuple[int, int]]:
    pos = mrna_seq.find(cds_seq)
    if pos >= 0:
        return pos, pos + len(cds_seq)
    return None


def build_equalized_utr_rescue_reference(
    loci_df: pd.DataFrame,
    mrna_fa_path: str,
    cds_fa_path: str,
    outdir: str,
    utr_cutoff: float = 0.50,
    rescue_all: bool = False,
    html_report: bool = True,
) -> dict:
    """
    Build a Tier-2 Equalized-UTR Shared-Window Rescue transcriptome FASTA for either
    pairwise homoeologs (gene_A, gene_B) or hexaploid triads (gene_A, gene_B, gene_D).
    """
    t0 = time.perf_counter()
    os.makedirs(outdir, exist_ok=True)

    is_triad = "gene_D" in loci_df.columns
    sub_cols = ["gene_A", "gene_B", "gene_D"] if is_triad else ["gene_A", "gene_B"]
    id_col = "triad_id" if "triad_id" in loci_df.columns else ("pair_id" if "pair_id" in loci_df.columns else None)

    mrna_seqs = read_fasta_dict(mrna_fa_path, strip_gene_tag=True)
    cds_seqs  = read_fasta_dict(cds_fa_path, strip_gene_tag=True)

    rescued_fa: Dict[str, str] = {}
    manifest_rows = []
    n_matched, n_rescued, n_kept_t1 = 0, 0, 0
    t2_before, t2_after = [], []

    for idx, row in loci_df.iterrows():
        lid = str(row[id_col]) if id_col else f"Locus_{idx+1:05d}"
        genes = [str(row[c]).strip() for c in sub_cols]

        coords = {}
        ok = True
        for g in genes:
            if g not in mrna_seqs or g not in cds_seqs:
                ok = False
                break
            loc = _locate_cds_in_mrna(mrna_seqs[g], cds_seqs[g])
            if loc is None:
                ok = False
                break
            s, e = loc
            mseq = mrna_seqs[g]
            coords[g] = (mseq, s, e, s, len(mseq) - e)

        if not ok:
            for g in genes:
                if g in mrna_seqs:
                    rescued_fa[g] = mrna_seqs[g]
            manifest_rows.append({
                "locus_id": lid,
                **{c: row[c] for c in sub_cols},
                "dUTR_before": np.nan, "dUTR_after": np.nan,
                "shared_u5_bp": np.nan, "shared_u3_bp": np.nan,
                "Rescue_Status": "UNMATCHED_KEPT_FULL",
            })
            continue

        n_matched += 1
        utr_tots = [coords[g][3] + coords[g][4] for g in genes]
        if is_triad:
            d_ab = abs(np.log2((utr_tots[0] + 100.0) / (utr_tots[1] + 100.0)))
            d_ad = abs(np.log2((utr_tots[0] + 100.0) / (utr_tots[2] + 100.0)))
            d_bd = abs(np.log2((utr_tots[1] + 100.0) / (utr_tots[2] + 100.0)))
            dutr_before = float(max(d_ab, d_ad, d_bd))
            abs_before = dutr_before
        else:
            dutr_before = float(np.log2((utr_tots[0] + 100.0) / (utr_tots[1] + 100.0)))
            abs_before = abs(dutr_before)

        need_rescue = rescue_all or (abs_before >= utr_cutoff)
        if need_rescue:
            sh_u5 = min(coords[g][3] for g in genes)
            sh_u3 = min(coords[g][4] for g in genes)
            for g in genes:
                mseq, s, e, _, _ = coords[g]
                rescued_fa[g] = mseq[s - sh_u5 : e + sh_u3]
            dutr_after = 0.0
            status = "RESCUED_EQUALIZED_WINDOW"
            n_rescued += 1
            if abs_before >= utr_cutoff:
                t2_before.append(abs_before)
                t2_after.append(0.0)
        else:
            sh_u5 = np.nan
            sh_u3 = np.nan
            for g in genes:
                rescued_fa[g] = coords[g][0]
            dutr_after = dutr_before
            status = "KEPT_TIER1_FULL_MRNA"
            n_kept_t1 += 1

        manifest_rows.append({
            "locus_id": lid,
            **{c: row[c] for c in sub_cols},
            "utr_A_before_bp": utr_tots[0],
            "utr_B_before_bp": utr_tots[1],
            **({"utr_D_before_bp": utr_tots[2]} if is_triad else {}),
            "dUTR_before": round(dutr_before, 4),
            "dUTR_after": round(dutr_after, 4),
            "shared_u5_bp": int(sh_u5) if pd.notna(sh_u5) else np.nan,
            "shared_u3_bp": int(sh_u3) if pd.notna(sh_u3) else np.nan,
            "Rescue_Status": status,
        })

    for g, seq in mrna_seqs.items():
        if g not in rescued_fa:
            rescued_fa[g] = seq

    fa_out = os.path.join(outdir, "rescued_transcriptome.fa")
    with open(fa_out, "w", encoding="utf-8") as fout:
        for g in sorted(rescued_fa.keys()):
            fout.write(f">{g}\n{rescued_fa[g]}\n")

    df_man = pd.DataFrame(manifest_rows)
    df_man.to_csv(os.path.join(outdir, "rescue_manifest.tsv"), sep="\t", index=False)

    summary = {
        "mode": "rescue",
        "version": "2.0.0",
        "ploidy_mode": "triads" if is_triad else "pairs",
        "utr_cutoff_log2": utr_cutoff,
        "rescue_all": bool(rescue_all),
        "n_loci_total": int(len(loci_df)),
        "n_matched_both": int(n_matched),
        "n_rescued_equalized": int(n_rescued),
        "n_kept_tier1_full": int(n_kept_t1),
        "tier2_mean_abs_dUTR_before": round(float(np.mean(t2_before)), 4) if t2_before else 0.0,
        "tier2_mean_abs_dUTR_after": round(float(np.mean(t2_after)), 4) if t2_after else 0.0,
        "n_transcripts_written_to_fasta": int(len(rescued_fa)),
        "rescued_fasta_path": os.path.abspath(fa_out),
        "runtime_seconds": round(time.perf_counter() - t0, 3),
    }
    with open(os.path.join(outdir, "rescue_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    plot_fp = os.path.join(outdir, "rescue_diagnostic_plot.png")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        sub_m = df_man.dropna(subset=["dUTR_before", "dUTR_after"])
        fig, ax = plt.subplots(figsize=(6.4, 4.4))
        resc = sub_m["Rescue_Status"] == "RESCUED_EQUALIZED_WINDOW"
        ax.scatter(sub_m.loc[~resc, "dUTR_before"].abs(), sub_m.loc[~resc, "dUTR_after"].abs(),
                   s=28, color="#56B4E9", alpha=0.85, label=f"Tier-1 Kept Full (n={(~resc).sum()})")
        ax.scatter(sub_m.loc[resc, "dUTR_before"].abs(), sub_m.loc[resc, "dUTR_after"].abs(),
                   s=36, color="#009E73", edgecolor="#1B365D", lw=0.5, alpha=0.9, label=f"Tier-2 Equalized Rescue (n={resc.sum()})")
        mx = max(float(sub_m["dUTR_before"].abs().max()), 1.0) * 1.08
        ax.plot([0, mx], [0, mx], color="#94A3B8", lw=0.9, ls="--", label="No change (y = x)")
        ax.axvline(utr_cutoff, color="#D55E00", lw=1.0, ls=":")
        ax.set_xlim(-0.08, mx)
        ax.set_ylim(-0.12, max(float(sub_m.loc[~resc, "dUTR_before"].abs().max()) * 1.4 if (~resc).any() else 0.8, 0.85))
        ax.set_xlabel("Before Rescue: |dUTR| Asymmetry (log2)")
        ax.set_ylabel("After Equalized-UTR Rescue: |dUTR| (log2)")
        ax.set_title("Tier-2 Equalized-UTR Shared-Window Rescue")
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
            title="Tier-2 Equalized-UTR Shared-Window Rescue",
            mode="rescue",
            summary=summary,
            table_df=df_man,
            plot_paths=[("Before vs. After Tier-2 Equalized-UTR Rescue", plot_fp)] if plot_fp else [],
        )

    return summary
