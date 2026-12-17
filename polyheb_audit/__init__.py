"""
polyheb-audit: Two-Tier UTR-Asymmetry & Feature-Space Auditor for Polyploid RNA-Seq.
"""

__version__ = "2.0.0"

from .io_parsers import (
    SUPPORTED_FORMATS,
    detect_quant_format,
    load_quantification,
    load_tx2gene,
    parse_gff3_utr_and_tx2gene,
)
from .core import (
    CLS7_ORDER,
    WHEAT_7_CENTROIDS,
    assign_ternary_7class,
    run_batch_audit,
    run_pairs_audit,
    run_triads_audit,
)
from .rescue import build_equalized_utr_rescue_reference
from .report_html import generate_html_report

__all__ = [
    "__version__",
    "SUPPORTED_FORMATS",
    "detect_quant_format",
    "load_quantification",
    "load_tx2gene",
    "parse_gff3_utr_and_tx2gene",
    "CLS7_ORDER",
    "WHEAT_7_CENTROIDS",
    "assign_ternary_7class",
    "run_pairs_audit",
    "run_triads_audit",
    "run_batch_audit",
    "build_equalized_utr_rescue_reference",
    "generate_html_report",
]
