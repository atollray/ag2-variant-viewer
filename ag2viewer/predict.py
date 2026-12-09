"""AlphaGenome 2 adapter and lossless numeric prediction archives."""
import io
import json
import os
from dataclasses import asdict
from importlib.metadata import version
from pathlib import Path

import numpy as np


def api_key():
    value = os.environ.get("ALPHA_GENOME_API_KEY", "").strip()
    if not value:
        path = Path.home() / ".config" / "alphagenome" / "api_key.txt"
        if path.is_file():
            value = path.read_text(encoding="utf-8-sig").strip()
    if not value:
        raise ValueError("ALPHA_GENOME_API_KEY を設定してください。")
    return value


def archive(request, output, ref, alt):
    if ref is None and alt is None:
        return None
    metadata = {"format": 1, "sdk_version": version("alphagenome"), "request": asdict(request),
                "output": output, "alleles": {}}
    arrays = {}
    for label, tracks in (("REF", ref), ("ALT", alt)):
        if tracks is None:
            continue
        values = np.asarray(tracks.values)
        if values.ndim != 2 or values.shape[1] != len(tracks.metadata) or values.dtype.kind not in "fiu":
            raise ValueError("Unexpected prediction array")
        arrays[label] = values
        interval = tracks.interval
        info = {"tracks": json.loads(tracks.metadata.to_json(orient="records")),
                "interval": None if interval is None else [interval.chromosome, interval.start, interval.end]}
        if output == "SPLICE_JUNCTIONS":
            junctions = tracks.junctions
            arrays[label + "_start"] = np.array([j.start for j in junctions], dtype=np.int64)
            arrays[label + "_end"] = np.array([j.end for j in junctions], dtype=np.int64)
            arrays[label + "_strand"] = np.array([str(j.strand) for j in junctions], dtype="U1")
            arrays[label + "_chromosome"] = np.asarray([j.chromosome for j in junctions], dtype=str)
        else:
            info["resolution"] = int(tracks.resolution)
        metadata["alleles"][label] = info
    buffer = io.BytesIO()
    np.savez_compressed(buffer, metadata=np.asarray(json.dumps(metadata)), **arrays)
    return buffer.getvalue()


def fetch(request, names):
    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client

    client = dna_client.create(api_key(), model_version=dna_client.ModelVersion[request.model], timeout=180)
    prediction = client.predict_variant(
        interval=genome.Interval(request.chromosome, request.start, request.end),
        variant=genome.Variant(request.chromosome, request.position, request.ref, request.alt),
        organism=dna_client.Organism[request.organism], condition=request.condition,
        requested_outputs=[dna_client.OutputType[name] for name in names])
    return {name: archive(request, name, getattr(prediction.reference, name.lower()),
                          getattr(prediction.alternate, name.lower())) for name in names}
