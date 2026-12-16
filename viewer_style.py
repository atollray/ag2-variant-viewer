"""Shared light-theme colors for plots displayed in the SV viewer and exported as PNG."""

REF = "#0068C9"
ALT = "#FF2B2B"
GAIN = "#29B09D"
LOSS = "#6D3FC0"
INK = "#31333F"
MUTED = "#656A76"
GRID = "#E8EAF0"
BAND = "#E9EFF8"

# Draw REF last so ALT stays visible through the gaps where the curves overlap.
ALLELE_LINES = {
    "ALT": dict(color=ALT, width=2.2, dash="solid"),
    "REF": dict(color=REF, width=1.8, dash="5px,4px"),
}


def variant_label(variant_type):
    return {"欠失": "Deletion", "タンデム重複": "Tandem duplication",
            "挿入点": "Insertion site", "置換": "Substitution"}[variant_type]


KINDS = {"SV_DEL":"欠失", "SV_DUP":"タンデム重複", "INSERTION":"挿入点", "REPLACEMENT":"置換"}
