"""Stable selection and invalidation for saved and prepared predictions."""

import hashlib
import json
import os
from dataclasses import dataclass
from pathlib import Path

from .cache import SDK_VERSION, identity
from .detail import Prediction
from .run import GROUP


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, default=str).encode()).hexdigest()


def stamp(path):
    if not path:
        return None
    path = Path(path).resolve()
    try:
        stat = path.stat()
    except FileNotFoundError:
        return str(path), None
    return str(path), stat.st_size, stat.st_mtime_ns


@dataclass
class Target:
    case: str
    condition: str
    key: str = ""
    prepared: dict | None = None
    window: str = ""

    @property
    def label(self):
        source = self.key[:10] if self.key else "カタログ"
        return f"{self.case} · {self.condition} · {source}"

    def item(self, cache):
        if self.prepared is not None:
            return self.prepared
        return Prediction(cache, (self.key, self.case)).item()

    def metadata(self, cache):
        if self.prepared is not None:
            item = self.prepared
            directory = item["directory"]
            tracks = item["tracks_directory"]
            files = [directory / name for name in ("gene-loci.tsv", "transcripts.json", "observed-rna.npz")]
            files += [
                folder / name
                for folder in (tracks, tracks / "sv-region")
                for name in ("tracks.npz", "junctions.json")
            ]
            files.append(item["scores_file"])
            version = (item, [stamp(p) for p in files])
            path = None
            window = "catalog"
            model = item["model"]
        else:
            spec, version, path = cache.export_metadata((self.key, self.case))
            window = f"{spec['chromosome']}:{spec['start']}-{spec['end']}:."
            model = spec["model"]
        annotation = stamp(path or os.getenv("AG2_VIEWER_ANNOTATION"))
        fasta = os.getenv("AG2_VIEWER_FASTA")
        revision = digest(
            [
                self.key,
                self.case,
                self.condition,
                version,
                SDK_VERSION,
                annotation,
                stamp(fasta),
                stamp(fasta + ".fai") if fasta else None,
            ]
        )
        return dict(
            case=self.case,
            condition=self.condition,
            window=window,
            model=model,
            source=self.key or "catalog",
            annotation="GENCODE v46"
            if annotation and len(annotation) == 3
            else "catalog"
            if self.prepared
            else "",
            revision=revision,
        )


def saved_targets(cache, catalog):
    return [Target(variant, condition, key) for key, variant, condition in cache.library()] + [
        Target(case, item["condition_id"], prepared=item) for case, item in catalog.items()
    ]


def run_targets(run, scope, selected=None):
    if selected is None:
        if scope == "all":
            selected = run.groups.index
        else:
            if run.candidates is None:
                raise ValueError("レビュー・閾値通過の選択には summary が必要です。")
            rows = run.candidates
            if scope == "review":
                rows = rows.loc[rows.within_limit.eq("1")]
            selected = rows[GROUP].drop_duplicates().itertuples(index=False, name=None)
    for group in selected:
        variant, condition, window = group
        try:
            key, _ = identity(run.request(*group))
        except ValueError:
            key = ""
        yield Target(variant, condition, key, window=window)
