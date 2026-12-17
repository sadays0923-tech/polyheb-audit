"""
Native quantification & annotation parsers for polyheb-audit v2.0.0.

Directly ingests outputs from:
  - Salmon (quant.sf)
  - kallisto (abundance.tsv)
  - RSEM (*.genes.results / *.isoforms.results)
  - StringTie (-A gene_abund.tab)
  - featureCounts (Subread count tables with Length column)
  - Generic gene-level tables (gene_id, mrna_tpm, mrna_counts [, cds_counts])
  - GFF3 / GTF annotations (extracting CDS, mRNA, 5'-UTR, 3'-UTR, and tx2gene)
"""

import gzip
import re
from typing import Dict, Optional, Tuple

import numpy as np
import pandas as pd

SUPPORTED_FORMATS = ("auto", "salmon", "kallisto", "rsem", "stringtie", "featurecounts", "generic")


def open_text(path: str):
    return gzip.open(path, "rt", errors="ignore") if str(path).endswith(".gz") else open(path, "r", errors="ignore")


def load_tx2gene(path: str) -> Dict[str, str]:
    """Load a 2-column transcript-to-gene mapping table (TSV or CSV)."""
    sep = "," if str(path).lower().endswith(".csv") else "\t"
    df = pd.read_csv(path, sep=sep, comment="#")
    if df.shape[1] < 2:
        raise ValueError(f"tx2gene file must have at least 2 columns: {path}")
    c_tx = next((c for c in df.columns if c.lower() in ("txname", "transcript_id", "target_id", "name")), df.columns[0])
    c_gn = next((c for c in df.columns if c.lower() in ("geneid", "gene_id", "gene")), df.columns[1])
    sub = df[[c_tx, c_gn]].dropna()
    return dict(zip(sub[c_tx].astype(str).str.strip(), sub[c_gn].astype(str).str.strip()))


def _parse_attr(attr: str, key: str) -> Optional[str]:
    """Parse either GTF (key \"val\") or GFF3 (key=val) attributes."""
    m = re.search(rf'(?:^|[;\s]){key}\s+"([^"]+)"', attr)
    if m:
        return m.group(1).strip()
    m = re.search(rf'(?:^|[;\s]){key}="([^"]+)"', attr)
    if m:
        return m.group(1).strip()
    m = re.search(rf'(?:^|;){key}=([^;]+)', attr)
    if m:
        return m.group(1).strip()
    return None


def parse_gff3_utr_and_tx2gene(gff_path: str) -> Tuple[pd.DataFrame, Dict[str, str]]:
    """
    Parse GFF3 or GTF annotation to extract:
      1) utr_df: representative longest-CDS isoform per gene with
         gene_id, rep_transcript_id, strand, cds_bp, mrna_bp, utr_bp, utr5_bp, utr3_bp
      2) tx2gene: dict mapping transcript_id -> gene_id
    """
    m2g: Dict[str, str] = {}
    m_strand: Dict[str, str] = {}
    m_exons: Dict[str, list] = {}
    m_cds: Dict[str, list] = {}
    m_u5: Dict[str, int] = {}
    m_u3: Dict[str, int] = {}

    with open_text(gff_path) as fin:
        for line in fin:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            ftype, start, end, strand, attr = parts[2], int(parts[3]), int(parts[4]), parts[6], parts[8]
            span = end - start + 1

            if ftype in ("mRNA", "transcript"):
                tid = _parse_attr(attr, "ID") or _parse_attr(attr, "transcript_id")
                gid = _parse_attr(attr, "gene") or _parse_attr(attr, "gene_id") or _parse_attr(attr, "Parent")
                if tid and gid:
                    gid = gid.split(",")[0].replace("gene-", "").strip()
                    m2g[tid] = gid
                    m_strand[tid] = strand
            elif ftype in ("exon", "CDS", "five_prime_UTR", "three_prime_UTR"):
                parent_raw = _parse_attr(attr, "Parent") or _parse_attr(attr, "transcript_id")
                if not parent_raw:
                    continue
                gid_fallback = _parse_attr(attr, "gene") or _parse_attr(attr, "gene_id")
                for pid in parent_raw.split(","):
                    pid = pid.strip()
                    if pid not in m2g and gid_fallback:
                        m2g[pid] = gid_fallback.split(",")[0].replace("gene-", "").strip()
                        m_strand[pid] = strand
                    if pid not in m2g:
                        continue
                    if ftype == "exon":
                        m_exons.setdefault(pid, []).append((start, end))
                    elif ftype == "CDS":
                        m_cds.setdefault(pid, []).append((start, end))
                    elif ftype == "five_prime_UTR":
                        m_u5[pid] = m_u5.get(pid, 0) + span
                    elif ftype == "three_prime_UTR":
                        m_u3[pid] = m_u3.get(pid, 0) + span

    best: Dict[str, dict] = {}
    for tid, gid in m2g.items():
        cds_iv = m_cds.get(tid, [])
        ex_iv = m_exons.get(tid, [])
        cl = sum(e - s + 1 for s, e in cds_iv)
        el = sum(e - s + 1 for s, e in ex_iv)
        if cl <= 0 or el < cl:
            continue
        prev = best.get(gid)
        if prev is not None and cl <= prev["cds_bp"]:
            continue

        total_utr = max(0, el - cl)
        if tid in m_u5 or tid in m_u3:
            u5 = m_u5.get(tid, 0)
            u3 = m_u3.get(tid, 0)
        else:
            cds_min = min(s for s, _ in cds_iv)
            cds_max = max(e for _, e in cds_iv)
            left_utr = sum(max(0, min(e, cds_min - 1) - s + 1) for s, e in ex_iv if s < cds_min)
            right_utr = sum(max(0, e - max(s, cds_max + 1) + 1) for s, e in ex_iv if e > cds_max)
            if m_strand.get(tid, "+") == "-":
                u5, u3 = right_utr, left_utr
            else:
                u5, u3 = left_utr, right_utr

        best[gid] = {
            "gene_id": gid,
            "rep_transcript_id": tid,
            "strand": m_strand.get(tid, "+"),
            "cds_bp": int(cl),
            "mrna_bp": int(el),
            "utr_bp": int(total_utr),
            "utr5_bp": int(u5),
            "utr3_bp": int(u3),
        }

    utr_df = pd.DataFrame(list(best.values()))
    return utr_df, m2g


def detect_quant_format(path: str) -> str:
    """Auto-detect quantification file format from its header columns."""
    with open_text(path) as fin:
        header_line = ""
        for line in fin:
            if not line.strip() or line.startswith("#"):
                continue
            header_line = line.rstrip("\n")
            break
    if not header_line:
        raise ValueError(f"Empty quantification file: {path}")

    sep = "\t" if "\t" in header_line else ","
    cols = [c.strip() for c in header_line.split(sep)]
    cset = set(cols)

    if {"Name", "TPM", "NumReads"}.issubset(cset):
        return "salmon"
    if {"target_id", "est_counts", "tpm"}.issubset(cset):
        return "kallisto"
    if {"expected_count", "TPM"}.issubset(cset) and ("gene_id" in cset or "transcript_id" in cset):
        return "rsem"
    if {"Gene ID", "TPM"}.issubset(cset):
        return "stringtie"
    if {"Geneid", "Chr", "Start", "End", "Length"}.issubset(cset):
        return "featurecounts"
    if {"gene_id", "mrna_tpm", "mrna_counts"}.issubset(cset):
        return "generic"
    raise ValueError(
        f"Could not auto-detect quantification format for {path}. "
        f"Found columns: {cols[:10]}. Pass --quant-format explicitly."
    )


def _aggregate_to_gene(
    ids: pd.Series,
    counts: pd.Series,
    tpm: pd.Series,
    tx2gene: Optional[Dict[str, str]],
) -> pd.DataFrame:
    df = pd.DataFrame({
        "id": ids.astype(str).str.strip(),
        "mrna_counts": counts.astype(float),
        "mrna_tpm": tpm.astype(float),
    })
    if tx2gene:
        mapped = df["id"].map(tx2gene)
        if mapped.notna().mean() >= 0.50:
            df["gene_id"] = mapped
            df = df.dropna(subset=["gene_id"])
        else:
            df["gene_id"] = df["id"]
    else:
        df["gene_id"] = df["id"]

    return df.groupby("gene_id", as_index=False)[["mrna_tpm", "mrna_counts"]].sum()


def _parse_single_quant(
    path: str,
    fmt: str = "auto",
    tx2gene: Optional[Dict[str, str]] = None,
) -> Tuple[pd.DataFrame, dict]:
    actual_fmt = detect_quant_format(path) if fmt == "auto" else fmt.lower()
    if actual_fmt not in SUPPORTED_FORMATS or actual_fmt == "auto":
        raise ValueError(f"Unsupported format: {fmt}. Choose from {SUPPORTED_FORMATS}.")

    meta = {"detected_format": actual_fmt, "counts_estimated_from_tpm": False}

    if actual_fmt == "generic":
        sep = "," if str(path).lower().endswith(".csv") else "\t"
        raw = pd.read_csv(path, sep=sep, comment="#")
        cols = ["gene_id", "mrna_tpm", "mrna_counts"]
        if "cds_counts" in raw.columns:
            cols.append("cds_counts")
        df = raw[cols].copy()
        df["gene_id"] = df["gene_id"].astype(str).str.strip()
        df["mrna_tpm"] = df["mrna_tpm"].astype(float)
        df["mrna_counts"] = df["mrna_counts"].astype(float)
        if "cds_counts" in df.columns:
            df["cds_counts"] = df["cds_counts"].astype(float)
        df = df.groupby("gene_id", as_index=False).sum(numeric_only=True)

    elif actual_fmt == "salmon":
        raw = pd.read_csv(path, sep="\t")
        df = _aggregate_to_gene(raw["Name"], raw["NumReads"], raw["TPM"], tx2gene)

    elif actual_fmt == "kallisto":
        raw = pd.read_csv(path, sep="\t")
        df = _aggregate_to_gene(raw["target_id"], raw["est_counts"], raw["tpm"], tx2gene)

    elif actual_fmt == "rsem":
        raw = pd.read_csv(path, sep="\t")
        id_col = "gene_id" if "gene_id" in raw.columns else "transcript_id"
        use_map = tx2gene if id_col == "transcript_id" else None
        df = _aggregate_to_gene(raw[id_col], raw["expected_count"], raw["TPM"], use_map)

    elif actual_fmt == "stringtie":
        raw = pd.read_csv(path, sep="\t")
        df_st = raw.groupby("Gene ID", as_index=False)["TPM"].sum()
        df_st = df_st.rename(columns={"Gene ID": "gene_id", "TPM": "mrna_tpm"})
        df_st["gene_id"] = df_st["gene_id"].astype(str).str.strip()
        if {"Coverage", "Start", "End"}.issubset(raw.columns):
            tmp = raw.copy()
            tmp["_len"] = np.maximum((tmp["End"].astype(float) - tmp["Start"].astype(float) + 1.0), 1.0)
            tmp["_raw_proxy"] = tmp["Coverage"].astype(float) * tmp["_len"] / 150.0
            cnt_map = tmp.groupby("Gene ID")["_raw_proxy"].sum().to_dict()
            df_st["mrna_counts"] = df_st["gene_id"].map(lambda g: float(cnt_map.get(g, 0.0)))
        else:
            df_st["mrna_counts"] = df_st["mrna_tpm"] * 10.0
        meta["counts_estimated_from_tpm"] = True
        df = df_st

    elif actual_fmt == "featurecounts":
        raw = pd.read_csv(path, sep="\t", comment="#")
        cnt_col = raw.columns[-1]
        counts = raw[cnt_col].astype(float).values
        lengths_kb = np.maximum(raw["Length"].astype(float).values / 1000.0, 1e-6)
        rpk = counts / lengths_kb
        scale = max(float(rpk.sum()) / 1e6, 1e-12)
        tpm = rpk / scale
        df = pd.DataFrame({
            "gene_id": raw["Geneid"].astype(str).str.strip(),
            "mrna_tpm": tpm,
            "mrna_counts": counts,
        }).groupby("gene_id", as_index=False)[["mrna_tpm", "mrna_counts"]].sum()

    # Exact Bioconductor tximport(countsFromAbundance = "scaledTPM") identity
    total_cnt = max(float(df["mrna_counts"].sum()), 1.0)
    df["scaled_tpm_counts"] = df["mrna_tpm"].astype(float) * (total_cnt / 1e6)
    return df, meta


def load_quantification(
    path: str,
    fmt: str = "auto",
    tx2gene: Optional[Dict[str, str]] = None,
    tx2gene_path: Optional[str] = None,
    gff_path: Optional[str] = None,
    cds_quant_path: Optional[str] = None,
    cds_fmt: str = "auto",
) -> Tuple[pd.DataFrame, dict]:
    """
    Unified entry point to load gene-level full-mRNA quantification (and optional Primary CDS counts)
    from any supported RNA-seq engine.
    """
    t2g = dict(tx2gene) if tx2gene else None
    if t2g is None and tx2gene_path:
        t2g = load_tx2gene(tx2gene_path)
    elif t2g is None and gff_path:
        _, t2g = parse_gff3_utr_and_tx2gene(gff_path)

    df, meta = _parse_single_quant(path, fmt=fmt, tx2gene=t2g)

    if cds_quant_path:
        df_cds, meta_cds = _parse_single_quant(cds_quant_path, fmt=cds_fmt, tx2gene=t2g)
        cds_map = df_cds.set_index("gene_id")["mrna_counts"].to_dict()
        df["cds_counts"] = df["gene_id"].map(lambda g: float(cds_map.get(g, 0.0)))
        meta["cds_format"] = meta_cds["detected_format"]

    return df, meta
