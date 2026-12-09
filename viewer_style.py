"""Shared light-theme colors for plots displayed in the SV viewer and exported as PNG."""

REF = "#0068C9"
ALT = "#FF2B2B"
GAIN = "#29B09D"
LOSS = "#6D3FC0"
INK = "#31333F"
MUTED = "#656A76"
GRID = "#E8EAF0"
BAND = "#E9EFF8"


def variant_label(variant_type):
    return {"欠失": "Deletion", "タンデム重複": "Tandem duplication"}[variant_type]
