"""Read prepared catalogs relative to their own directory."""
import json
from pathlib import Path


def prepared_catalog(catalog_path):
    catalog = {}
    path = Path(catalog_path).expanduser() if catalog_path else None
    archive = json.loads(path.read_text(encoding="utf-8-sig")) if path else {"variants": []}
    for entry in archive["variants"]:
        case = entry["case"]
        if case in catalog or entry["kind"] not in ("SV_DEL", "SV_DUP"):
            raise ValueError("変異 ID の重複、または未対応の変異種別です。")
        item = dict(entry)
        for field in ("directory", "tracks_directory", "scores_file"):
            item[field] = path.parent / entry[field]
        for field in ("condition_id", "condition_label", "model", "min_rna_abs_lfc"):
            item[field] = archive[field]
        catalog[case] = item
    return catalog
