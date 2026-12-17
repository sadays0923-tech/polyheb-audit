"""
Standalone zero-dependency interactive HTML audit report generator for polyheb-audit v2.0.0.
Embeds diagnostic plots as base64 PNGs and provides client-side search, Tier filtering,
column sorting, and filtered CSV export with zero external CDN dependencies.
"""

import base64
import html
import json
import os
from datetime import datetime
from typing import List, Optional, Tuple

import pandas as pd


def _img_to_b64(path: Optional[str]) -> str:
    if not path or not os.path.exists(path):
        return ""
    with open(path, "rb") as f:
        return base64.b64encode(f.read()).decode("ascii")


def generate_html_report(
    out_html: str,
    title: str,
    mode: str,
    summary: dict,
    table_df: pd.DataFrame,
    plot_paths: Optional[List[Tuple[str, str]]] = None,
    max_table_rows: int = 2000,
) -> str:
    """Write a self-contained interactive HTML report to out_html."""
    plot_blocks = []
    for caption, ppath in (plot_paths or []):
        b64 = _img_to_b64(ppath)
        if b64:
            plot_blocks.append(
                f'<div class="plot-card">'
                f'<h3>{html.escape(caption)}</h3>'
                f'<img src="data:image/png;base64,{b64}" alt="{html.escape(caption)}"/>'
                f'</div>'
            )

    kpi_items = []
    if mode == "pairs":
        kpi_items = [
            ("Expressed Pairs", f"{summary.get('n_pairs_expressed', 0):,}", f"of {summary.get('n_pairs_total', 0):,} total"),
            ("Tier-2 High-UTR Flagged", f"{summary.get('n_tier2_high_utr_flagged', 0):,}", f"{summary.get('pct_tier2_flagged', 0):.1f}% (|dUTR|>={summary.get('utr_cutoff_log2', 0.5)})"),
            ("Raw Flip Surge (Low -> High)", f"{summary.get('mRNA_Raw_flip_lowUTR_pct', 0)}% -> {summary.get('mRNA_Raw_flip_highUTR_pct', 0)}%", f"Bias~dUTR rho = {summary.get('mRNA_Raw_bias_vs_dUTR_spearman', 'NA')}"),
            ("Critical Dual-Trap Flags", f"{summary.get('n_dual_trap_critical_flags', 0):,}", f"Fisher P = {summary.get('mRNA_Raw_fisher_p', 'NA')}"),
            ("Runtime / Peak RAM", f"{summary.get('runtime_seconds', 0):.3f} s", f"{summary.get('peak_python_memory_mb', 0):.2f} MB Python RAM"),
        ]
    elif mode == "triads":
        kpi_items = [
            ("Expressed Triads", f"{summary.get('n_triads_expressed', 0):,}", f"of {summary.get('n_triads_total', 0):,} total"),
            ("Tier-2 High-UTR Triads", f"{summary.get('n_tier2_high_utr_flagged', 0):,}", f"{summary.get('pct_tier2_flagged', 0):.1f}% (max|dUTR|>={summary.get('utr_cutoff_log2', 0.5)})"),
            ("cDNA Raw 7-Class Mismatch", f"{summary.get('cDNA_Raw_7Class_Mismatch_LowUTR_Pct', 0)}% -> {summary.get('cDNA_Raw_7Class_Mismatch_HighUTR_Pct', 0)}%", f"All: {summary.get('cDNA_Raw_7Class_Mismatch_All_Pct', 0)}%"),
            ("Balanced False Polarization", f"{summary.get('CDS_Raw_Balanced_FalsePolarization_HighUTR_Pct', summary.get('cDNA_Raw_Balanced_FalsePolarization_HighUTR_Pct', 0))}%", "High-UTR Balanced triads"),
            ("Runtime / Peak RAM", f"{summary.get('runtime_seconds', 0):.3f} s", f"{summary.get('peak_python_memory_mb', 0):.2f} MB Python RAM"),
        ]
    elif mode == "batch":
        kpi_items = [
            ("Samples Audited", f"{summary.get('n_samples', 0)}", f"Conditions: {', '.join(summary.get('conditions', []))}"),
            ("Mean Expressed Loci", f"{summary.get('mean_expressed_loci', 0):,.1f}", f"of {summary.get('n_loci_total', 0):,} total"),
            ("Mean Raw Flip (Low -> High)", f"{summary.get('mean_mRNA_Raw_flip_lowUTR_pct', 0):.1f}% -> {summary.get('mean_mRNA_Raw_flip_highUTR_pct', 0):.1f}%", f"Mean rho = {summary.get('mean_bias_vs_dUTR_rho', 'NA')}"),
            ("Recurrent Dual-Trap Loci", f"{summary.get('n_recurrent_dual_trap_loci', 0):,}", "Discordant in >=50% samples"),
            ("DESeq2 Matrix Ready", "scaledTPM", f"{summary.get('deseq2_genes_exported', 0):,} genes exported"),
        ]
    elif mode == "rescue":
        kpi_items = [
            ("Loci Processed", f"{summary.get('n_loci_total', 0):,}", f"Matched in FASTA: {summary.get('n_matched_both', 0):,}"),
            ("Tier-2 Loci Rescued", f"{summary.get('n_rescued_equalized', 0):,}", "Equalized shared 5'/3' UTR"),
            ("Tier-1 Loci Preserved Full", f"{summary.get('n_kept_tier1_full', 0):,}", "Zero UTR read loss on safe loci"),
            ("Mean |dUTR| (Tier-2)", f"{summary.get('tier2_mean_abs_dUTR_before', 0):.3f} -> {summary.get('tier2_mean_abs_dUTR_after', 0):.3f}", "Exact UTR symmetry restored"),
            ("Runtime", f"{summary.get('runtime_seconds', 0):.3f} s", "Engine: Equalized-UTR Rescue"),
        ]

    kpi_html = "\n".join(
        f'<div class="kpi"><div class="kpi-lbl">{html.escape(k)}</div>'
        f'<div class="kpi-val">{html.escape(v)}</div>'
        f'<div class="kpi-sub">{html.escape(sub)}</div></div>'
        for k, v, sub in kpi_items
    )

    disp = table_df.copy()
    action_col = next((c for c in ("Audit_Action", "Rescue_Status", "Batch_Risk_Class") if c in disp.columns), None)
    if action_col and len(disp) > max_table_rows:
        is_flag = disp[action_col].astype(str).str.contains("FLAG|RESCUED|HIGH_RISK|RECURRENT", case=False, na=False)
        disp = pd.concat([disp[is_flag], disp[~is_flag]], ignore_index=True).head(max_table_rows)
        trunc_note = f"Showing top {len(disp):,} prioritized loci (flagged Tier-2 first) out of {len(table_df):,} total. Full table is in the TSV file."
    else:
        trunc_note = f"Showing all {len(disp):,} loci."

    pref_cols = [
        "pair_id", "triad_id", "locus_id", "gene_A", "gene_B", "gene_D",
        "dUTR_log2", "max_abs_utr_asym", "dUTR_before", "dUTR_after",
        "HEB_scaledTPM", "HEB_mRNA_Raw", "HEB_CDS_Raw",
        "Ref_cls7", "cDNA_Raw_cls7", "CDS_Raw_cls7", "shift_CDS_Raw",
        "Mean_HEB_scaledTPM", "Mean_HEB_mRNA_Raw", "Samples_Discordant", "Samples_Expressed",
        "UTR_Tier", "Audit_Action", "Batch_Risk_Class", "Rescue_Status",
    ]
    keep_cols = [c for c in pref_cols if c in disp.columns] or list(disp.columns[:10])
    disp = disp[keep_cols].copy()

    for c in disp.columns:
        if pd.api.types.is_float_dtype(disp[c]):
            disp[c] = disp[c].round(4)

    headers_html = "".join(
        f'<th onclick="sortTable({idx})">{html.escape(col)} &#x21D5;</th>'
        for idx, col in enumerate(disp.columns)
    )

    rows_html_list = []
    for _, row in disp.iterrows():
        act_val = str(row[action_col]) if action_col else ""
        if any(k in act_val.upper() for k in ("HIGH_RISK", "RECURRENT", "RESCUED")):
            rcls = "tier-crit"
        elif "TIER2" in act_val.upper() or "FLAG" in act_val.upper():
            rcls = "tier-warn"
        elif "PASS" in act_val.upper() or "KEPT_TIER1" in act_val.upper() or "SAFE" in act_val.upper():
            rcls = "tier-safe"
        else:
            rcls = "tier-other"

        tds = []
        for col in disp.columns:
            val = "" if pd.isna(row[col]) else str(row[col])
            if col == action_col:
                tds.append(f'<td><span class="badge {rcls}">{html.escape(val)}</span></td>')
            else:
                tds.append(f"<td>{html.escape(val)}</td>")
        rows_html_list.append(f'<tr data-tier="{rcls}">{"".join(tds)}</tr>')

    summary_json_pretty = html.escape(json.dumps(summary, indent=2))
    ts_str = datetime.now().strftime("%Y-%m-%d %H:%M")
    plot_section = ('<div class="plot-grid">' + "".join(plot_blocks) + "</div>") if plot_blocks else ""

    html_parts = [
        "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"UTF-8\"/>\n",
        "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1.0\"/>\n",
        f"<title>{html.escape(title)} - polyheb-audit v2.0.0</title>\n",
        "<style>\n",
        "  :root { --navy:#1B365D; --teal:#006A52; --bg:#F6F8FB; --card:#FFFFFF; --border:#CBD5E1; --text:#1E293B; --muted:#64748B; }\n",
        "  * { box-sizing:border-box; }\n",
        "  body { font-family:-apple-system,BlinkMacSystemFont,'Segoe UI',Arial,sans-serif; margin:0; background:var(--bg); color:var(--text); line-height:1.45; }\n",
        "  header { background:linear-gradient(120deg,var(--navy),var(--teal)); color:#fff; padding:22px 32px; }\n",
        "  header h1 { margin:0 0 6px 0; font-size:21px; } header p { margin:0; font-size:13px; opacity:0.92; }\n",
        "  .container { max-width:1380px; margin:22px auto; padding:0 24px 48px 24px; }\n",
        "  .kpi-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(220px,1fr)); gap:14px; margin-bottom:20px; }\n",
        "  .kpi { background:var(--card); border:1px solid var(--border); border-top:4px solid var(--teal); border-radius:8px; padding:14px 16px; }\n",
        "  .kpi-lbl { font-size:11px; text-transform:uppercase; letter-spacing:0.04em; color:var(--muted); font-weight:700; }\n",
        "  .kpi-val { font-size:21px; font-weight:800; color:var(--navy); margin:4px 0; } .kpi-sub { font-size:12px; color:var(--muted); }\n",
        "  .protocol-box { background:#EDF6F3; border-left:5px solid var(--teal); border-radius:6px; padding:13px 18px; margin-bottom:20px; font-size:13px; }\n",
        "  .plot-grid { display:grid; grid-template-columns:repeat(auto-fit,minmax(460px,1fr)); gap:16px; margin-bottom:22px; }\n",
        "  .plot-card { background:var(--card); border:1px solid var(--border); border-radius:8px; padding:14px; text-align:center; }\n",
        "  .plot-card h3 { margin:0 0 10px 0; font-size:14px; color:var(--navy); } .plot-card img { max-width:100%; height:auto; }\n",
        "  .card { background:var(--card); border:1px solid var(--border); border-radius:8px; padding:16px; margin-bottom:20px; }\n",
        "  .controls { display:flex; flex-wrap:wrap; gap:10px; align-items:center; margin-bottom:12px; }\n",
        "  .controls input { padding:7px 11px; border:1px solid var(--border); border-radius:6px; font-size:13px; min-width:240px; }\n",
        "  .btn { padding:6px 12px; border:1px solid var(--border); background:#fff; border-radius:6px; cursor:pointer; font-size:12px; font-weight:600; color:var(--text); }\n",
        "  .btn.active { background:var(--navy); color:#fff; border-color:var(--navy); }\n",
        "  .btn.export { background:var(--teal); color:#fff; border-color:var(--teal); margin-left:auto; }\n",
        "  .table-wrap { overflow-x:auto; max-height:540px; border:1px solid var(--border); border-radius:6px; }\n",
        "  table { width:100%; border-collapse:collapse; font-size:12.2px; }\n",
        "  thead th { position:sticky; top:0; background:var(--navy); color:#fff; padding:8px 10px; text-align:left; cursor:pointer; white-space:nowrap; }\n",
        "  tbody td { padding:6px 10px; border-bottom:1px solid #E2E8F0; white-space:nowrap; }\n",
        "  tbody tr:nth-child(even) { background:#F8FAFC; }\n",
        "  .badge { display:inline-block; padding:2px 7px; border-radius:12px; font-size:11px; font-weight:700; }\n",
        "  .badge.tier-crit { background:#FEE2E2; color:#991B1B; } .badge.tier-warn { background:#FEF3C7; color:#92400E; }\n",
        "  .badge.tier-safe { background:#D1FAE5; color:#065F46; } .badge.tier-other { background:#E2E8F0; color:#475569; }\n",
        "  details summary { cursor:pointer; font-weight:700; color:var(--navy); font-size:13px; }\n",
        "  pre { background:#0F172A; color:#E2E8F0; padding:14px; border-radius:6px; overflow-x:auto; font-size:12px; }\n",
        "  .note { font-size:12px; color:var(--muted); margin-bottom:8px; }\n",
        "</style>\n</head>\n<body>\n",
        f"<header><h1>polyheb-audit v2.0.0 &mdash; {html.escape(title)}</h1>",
        f"<p>Two-Tier Polyploid UTR-Asymmetry &amp; Feature-Space Audit Report | Mode: <b>{html.escape(mode)}</b> | Generated: {ts_str}</p></header>\n",
        "<div class=\"container\">\n",
        f"  <div class=\"kpi-grid\">{kpi_html}</div>\n",
        "  <div class=\"protocol-box\"><b>Two-Tier Protocol Action Guide:</b> ",
        "(1) <b>Tier-1 Safe (|&Delta;UTR| &lt; 0.50):</b> Quantify full-length transcripts and import via Bioconductor ",
        "<code>tximport(..., countsFromAbundance = \"scaledTPM\")</code> (avoids <code>lengthScaledTPM</code> gene-length re-multiplication). ",
        "(2) <b>Tier-2 Flagged (|&Delta;UTR| &ge; 0.50):</b> Report dual-metric sensitivity, run <code>polyheb-audit --rescue-ref</code> to equalize shared 5'/3'-UTR windows, ",
        "or confirm UTR boundaries with long-read Iso-Seq/ONT or RT-qPCR.</div>\n",
        f"  {plot_section}\n",
        "  <div class=\"card\">\n    <div class=\"controls\">\n",
        "      <input type=\"text\" id=\"searchBox\" placeholder=\"Search gene / pair / triad ID...\" oninput=\"applyFilters()\"/>\n",
        "      <button class=\"btn active\" onclick=\"setTierFilter('all', this)\">All</button>\n",
        "      <button class=\"btn\" onclick=\"setTierFilter('tier-crit', this)\">Critical Dual-Trap / Rescued</button>\n",
        "      <button class=\"btn\" onclick=\"setTierFilter('tier-warn', this)\">Tier-2 Flagged</button>\n",
        "      <button class=\"btn\" onclick=\"setTierFilter('tier-safe', this)\">Tier-1 Safe</button>\n",
        "      <button class=\"btn export\" onclick=\"exportCSV()\">Export Filtered CSV</button>\n",
        "    </div>\n",
        f"    <div class=\"note\" id=\"rowCounter\">{html.escape(trunc_note)}</div>\n",
        f"    <div class=\"table-wrap\"><table id=\"auditTable\"><thead><tr>{headers_html}</tr></thead><tbody>{''.join(rows_html_list)}</tbody></table></div>\n",
        "  </div>\n",
        f"  <div class=\"card\"><details><summary>Full Machine-Readable Summary JSON</summary><pre>{summary_json_pretty}</pre></details></div>\n",
        "</div>\n<script>\n",
        "let currentTier='all', sortDir=1;\n",
        "function setTierFilter(tier, btn){ currentTier=tier; document.querySelectorAll('.controls .btn:not(.export)').forEach(b=>b.classList.remove('active')); btn.classList.add('active'); applyFilters(); }\n",
        "function applyFilters(){ const q=document.getElementById('searchBox').value.toLowerCase(); const rows=document.querySelectorAll('#auditTable tbody tr'); let vis=0; rows.forEach(r=>{ const ok=((currentTier==='all')||(r.getAttribute('data-tier')===currentTier))&&(!q||r.innerText.toLowerCase().includes(q)); r.style.display=ok?'':'none'; if(ok) vis++; }); document.getElementById('rowCounter').innerText='Visible rows: '+vis+' / '+rows.length; }\n",
        "function sortTable(colIdx){ const tb=document.querySelector('#auditTable tbody'); const rows=Array.from(tb.querySelectorAll('tr')); sortDir*=-1; rows.sort((a,b)=>{ const av=a.children[colIdx].innerText.trim(), bv=b.children[colIdx].innerText.trim(); const an=parseFloat(av), bn=parseFloat(bv); return (!isNaN(an)&&!isNaN(bn)) ? (an-bn)*sortDir : av.localeCompare(bv)*sortDir; }); rows.forEach(r=>tb.appendChild(r)); }\n",
        "function exportCSV(){ const t=document.getElementById('auditTable'); const lines=[]; lines.push(Array.from(t.querySelectorAll('thead th')).map(th=>'\"'+th.innerText.replace(/\\s*\\u21D5$/,'').replace(/\"/g,'\"\"')+'\"').join(',')); t.querySelectorAll('tbody tr').forEach(tr=>{ if(tr.style.display==='none') return; lines.push(Array.from(tr.querySelectorAll('td')).map(td=>'\"'+td.innerText.replace(/\"/g,'\"\"')+'\"').join(',')); }); const blob=new Blob([lines.join('\\n')],{type:'text/csv;charset=utf-8;'}); const u=URL.createObjectURL(blob); const a=document.createElement('a'); a.href=u; a.download='polyheb_audit_filtered.csv'; a.click(); URL.revokeObjectURL(u); }\n",
        "</script>\n</body>\n</html>\n",
    ]
    with open(out_html, "w", encoding="utf-8") as f:
        f.write("".join(html_parts))
    return out_html
