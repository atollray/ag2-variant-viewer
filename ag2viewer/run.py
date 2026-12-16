"""Read scorer TSV exports without modifying the run or recomputing its scores."""
from __future__ import annotations

import csv
import json
import re
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd


OUTPUTS = ("RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS")
EYE = "UBERON:0000019"
GROUP = ["input_id", "requested_condition", "scored_interval"]
WINDOW = re.compile(r"([^:\s]+):(\d+)-(\d+):\.")


def table(path: Path, required: list[str], rejected: dict[int, str] | None = None, *, optional=()) -> pd.DataFrame:
    if rejected is not None:
        csv.field_size_limit(max(csv.field_size_limit(), path.stat().st_size))
    omissions = dict(rejected or {})
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", strict=True)
        names = reader.fieldnames or []
        if len(set(names)) != len(names) or not set(required) <= set(names):
            raise ValueError(f"{path.name}: unexpected TSV header")
        required = [*required, *(field for field in optional if field in names)]
        records = []
        for row in reader:
            if reader.line_num in omissions:
                if (row.get("input_id") or "").strip() != omissions.pop(reader.line_num):
                    raise ValueError("Rejected variant ID differs from the original input")
                continue
            if None in row or any(row[name] is None for name in required):
                raise ValueError(f"{path.name}: malformed row {reader.line_num}")
            records.append({name: row[name] for name in required})
        if omissions:
            raise ValueError("Rejected records refer to missing input lines")
        return pd.DataFrame(records, columns=required, dtype=str)


@dataclass(frozen=True)
class Request:
    assembly: str
    organism: str
    model: str
    chromosome: str
    position: int
    ref: str = field(repr=False)
    alt: str = field(repr=False)
    start: int
    end: int
    condition: str


@dataclass
class Run:
    manifest: dict
    variants: pd.DataFrame
    ledger: pd.DataFrame
    groups: pd.DataFrame
    genes: pd.DataFrame | None
    candidates: pd.DataFrame | None

    threshold: float | None = None

    def overview(self, candidates: pd.DataFrame | None = None) -> pd.DataFrame:
        """Summarize the genes in scope, preserving the first review rank per window."""
        if candidates is None:
            rows = self.groups.index.to_frame(index=False)
            genes = self.genes
        else:
            rows = candidates[GROUP].drop_duplicates().reset_index(drop=True)
            genes = candidates
        if genes is None:
            return rows
        for score, label in (("rna_lfc", "rna_gene"), ("splicing_observed", "splice_gene")):
            values = pd.to_numeric(genes[score], errors="coerce")
            measured = genes.loc[values.notna(), GROUP + ["gene_name", "gene_id"]].copy()
            measured[label] = measured.gene_name.where(measured.gene_name.ne(""), measured.gene_id)
            measured[score] = values.loc[measured.index]
            rank = measured[score].abs() if score == "rna_lfc" else measured[score]
            best = rank.groupby([measured[c] for c in GROUP], sort=False).idxmax()
            rows = rows.merge(measured.loc[best, GROUP + [label, score]], how="left", on=GROUP, sort=False)
        counts = genes.groupby(GROUP, sort=False).gene_id.nunique()
        rows["gene_count"] = counts.reindex(pd.MultiIndex.from_frame(rows[GROUP]), fill_value=0).to_numpy()
        return rows

    def request(self, input_id: str, condition: str, interval: str) -> Request:
        key = (input_id, condition, interval)
        if key not in self.groups.index:
            raise ValueError("No successful scorer request at this window and condition")
        v = self.variants.loc[input_id]
        match = WINDOW.fullmatch(interval)
        if not match or match[1] != v.chromosome:
            raise ValueError("Chromosome or window differs from the run")
        start, end, pos = int(match[2]), int(match[3]), int(v.position)
        if not start < pos <= end or pos - 1 + len(v.ref) > end:
            raise ValueError("Variant is outside the recorded scoring window")
        if end - start != self.manifest["window_bp"]:
            raise ValueError("Window width differs from request.json")
        if v.ref == v.alt or not all(re.fullmatch("[ACGT]+", a) for a in (v.ref, v.alt)):
            raise ValueError("Expected distinct, explicit REF/ALT alleles")
        return Request(self.manifest["assembly"], self.manifest["organism"],
                       self.manifest["model_version"], v.chromosome, pos, v.ref, v.alt,
                       start, end, condition)


def read_run(directory: Path, summary: Path | None = None) -> Run:
    marker = directory / "request.json"
    original = marker.read_bytes()
    manifest = json.loads(original.decode("utf-8-sig"))
    if (manifest.get("assembly"), manifest.get("organism")) != ("GRCh38", "HOMO_SAPIENS"):
        raise ValueError("This release requires a human GRCh38 scorer run")
    if manifest.get("model_version") not in ("ALL_FOLDS", "FOLD_1") or not isinstance(manifest.get("window_bp"), int):
        raise ValueError("Missing or unsupported model/window metadata")
    fields = ["input_id", "chromosome", "position", "ref", "alt"]
    rejected = directory / "rejected.tsv"
    lines = {}
    if rejected.is_file():
        rows = table(rejected, ["line", "input_id"])
        lines = dict(zip(rows.line.astype(int), rows.input_id, strict=True))
    variants = table(directory / "variants.tsv", fields, lines)
    for col in fields:
        variants[col] = variants[col].str.strip()
    for col in ("ref", "alt"):
        variants[col] = variants[col].str.upper()
    variants = variants.set_index("input_id")
    if not variants.index.is_unique or "" in variants.index:
        raise ValueError("Missing or duplicate ID among accepted variants")
    ledger = table(directory / "requests.tsv", GROUP + ["requested_scorer", "status", "score_rows"])
    complete = ledger.loc[ledger.status.isin(["scored", "no_rows"])]
    groups = complete[GROUP].drop_duplicates().set_index(GROUP)
    if not set(complete.input_id) <= set(variants.index):
        raise ValueError("requests.tsv references missing variant IDs")
    genes = candidates = threshold = None
    if summary is not None:
        provenance = json.loads((summary / "summary.json").read_text(encoding="utf-8-sig"))
        if provenance.get("source_request") != manifest:
            raise ValueError("Summary and run manifests do not match; regenerate the summary from this run")
        threshold = (provenance.get("review_policy") or {}).get("min_rna_abs_lfc")
        genes = table(summary / "gene_conditions.tsv", GROUP + [
            "gene_id", "gene_name", "rna_lfc", "splicing_observed", "review_reasons"
        ], optional=("rna_rank", "rna_track", "rna_record", *OUTPUTS[1:]))
        if not pd.MultiIndex.from_frame(genes[GROUP]).isin(groups.index).all():
            raise ValueError("Summary contains a variant, window or condition absent from the run")
        pairs = table(summary / "review_pairs.tsv",
                      ["input_id", "gene_id", "review_order", "within_limit"])
        # Pairs merge hits across conditions. Keep only the rows that actually
        # triggered a review reason, using the original gene/condition detail.
        candidates = genes.loc[genes.review_reasons.ne("")].merge(
            pairs, on=["input_id", "gene_id"], how="inner", validate="many_to_one")
        candidates["review_order"] = pd.to_numeric(candidates.review_order)
        candidates = candidates.sort_values("review_order", kind="stable")
    if marker.read_bytes() != original:
        raise ValueError("Run exports changed during loading; open the run again")
    return Run(manifest, variants, ledger, groups, genes, candidates, threshold)
