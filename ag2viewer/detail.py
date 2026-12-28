"""Adapt saved SDK arrays to the reference-coordinate views used by prepared cases."""
import io
import json
import math
import os
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc

from .run import EYE
from .transcripts import representative_tags


def display_bounds(start, end, scope, *, span=None):
    """Pad a 1-based inclusive interval. Round each flank up to a whole base."""
    percent, minimum = {"gene": (5, 90), "junction": (20, 250), "variant": (20, 110)}[scope]
    length = span if span is not None else int(end) - int(start) + 1
    flank = max(minimum, math.ceil(length * percent / 100))
    return int(start) - flank, int(end) + flank


def extend_tracks(primary, extra):
    """Extend a saved track only across overlapping or immediately adjacent bases."""
    first, last = primary.index[0], primary.index[-1]
    if extra.empty or extra.index[-1] < first - 1 or extra.index[0] > last + 1:
        return primary
    return pd.concat([extra.loc[:first-1], primary, extra.loc[last+1:]])


@dataclass(frozen=True)
class Edit:
    first: int       # first changed reference base, or the base after an insertion
    ref_size: int
    alt_size: int
    inserted: str

    def indices(self, positions, window_start, width):
        ref = positions - window_start - 1
        after = positions >= self.first + self.ref_size
        alt = ref + after * (self.alt_size - self.ref_size)
        valid = (alt >= 0) & (alt < width)
        if self.ref_size != self.alt_size:
            valid &= (positions < self.first) | after
        return ref, alt, valid


def changed_alleles(req):
    left = 0
    n = min(len(req.ref), len(req.alt))
    while left < n and req.ref[left] == req.alt[left]:
        left += 1
    right = 0
    while right < n-left and req.ref[-1-right] == req.alt[-1-right]:
        right += 1
    alt = req.alt[left:len(req.alt)-right]
    return Edit(req.position + left, len(req.ref)-left-right, len(alt), alt)


def variant_span(req, edit, fasta=None):
    if edit.ref_size:
        return ("SV_DEL" if not edit.alt_size else "REPLACEMENT",
                edit.first, edit.first + edit.ref_size - 1)
    anchor = edit.first - 1
    if fasta and anchor >= edit.alt_size:
        from pyfaidx import Fasta
        with Fasta(str(fasta), as_raw=True, sequence_always_upper=True,
                   build_index=False, rebuild=False) as reference:
            seq = reference[req.chromosome]
            if seq[req.position-1:req.position-1+len(req.ref)] != req.ref:
                raise ValueError("FASTA の REF が run と一致しません。")
            if seq[anchor-edit.alt_size:anchor] == edit.inserted:
                return "SV_DUP", anchor-edit.alt_size+1, anchor
    return "INSERTION", max(1, anchor), max(1, anchor)


@lru_cache(maxsize=2)
def gene_batches(path, stamp):
    """Index only the gene ID column. A gene can span several record batches."""
    index = {}
    with pa.memory_map(path, "r") as file:
        schema = pa.ipc.open_file(file).schema
        column = schema.get_field_index("gene_id_nopatch")
        if column < 0:
            raise ValueError("GENCODE 注釈に gene_id_nopatch がありません。")
        opts = pa.ipc.IpcReadOptions(included_fields=[column])
        reader = pa.ipc.open_file(file, options=opts)
        for i in range(reader.num_record_batches):
            for gene in pc.unique(reader.get_batch(i).column(0)).to_pylist():
                index.setdefault(gene, []).append(i)
    return index


@lru_cache(maxsize=32)
def annotation(path, stamp, chrom, ids):
    index = gene_batches(path, stamp)
    batches = sorted({i for gene in ids for i in index.get(gene, ())})
    parts = []
    with pa.memory_map(path, "r") as file:
        columns = {"Chromosome", "Start", "End", "Strand", "Feature", "gene_id_nopatch", "transcript_id", "tag"}
        schema = pa.ipc.open_file(file).schema
        fields = [i for i, name in enumerate(schema.names) if name in columns]
        reader = pa.ipc.open_file(file, options=pa.ipc.IpcReadOptions(included_fields=fields))
        wanted = pa.array(ids)
        for i in batches:
            batch = reader.get_batch(i)
            matching = batch.filter(pc.and_(pc.equal(batch["Chromosome"], chrom),
                                          pc.is_in(batch["gene_id_nopatch"], value_set=wanted)))
            if matching.num_rows:
                parts.append(matching)
    empty = pd.DataFrame(columns=["start1", "end1", "chromosome", "strand"])
    if not parts:
        return empty, {}, {}
    rows = pa.Table.from_batches(parts).to_pandas()
    loci = rows.loc[rows.Feature=="gene", ["gene_id_nopatch","Chromosome","Start","End","Strand"]].copy()
    loci.columns = ["gene_id","chromosome","start1","end1","strand"]
    loci.start1 += 1
    tx = {}
    for (gene, transcript), exons in rows.loc[rows.Feature=="exon"].groupby(
            ["gene_id_nopatch", "transcript_id"], observed=True):
        tx.setdefault(gene, {})[transcript] = [(int(a)+1, int(b)) for a,b in
            exons.sort_values("Start")[["Start","End"]].itertuples(index=False,name=None)]
    return loci.set_index("gene_id"), tx, representative_tags(rows)


def transcript_tags(item, gene_id):
    pred = item.get("prediction")
    if pred is not None:
        return pred.tags
    # Legacy JSON stores exon coordinates only. Match versioned IDs exactly.
    path = os.environ.get("AG2_VIEWER_ANNOTATION")
    if not path or not Path(path).is_file():
        return {}
    return annotation(path, Path(path).stat().st_mtime_ns, item["chromosome"], (gene_id,))[2]


class Prediction:
    def __init__(self, cache, entry):
        self._native = {}
        self.cache = cache
        self.entry = entry
        self.req, rows, self.threshold, path = cache.saved(entry)
        self.edit = changed_alleles(self.req)
        self.status = cache.status(self.req)
        self.genes = pd.DataFrame(rows)
        for col in ("rna_lfc","rna_rank","rna_record","splicing_observed","SPLICE_SITES","SPLICE_SITE_USAGE","SPLICE_JUNCTIONS"):
            self.genes[col] = pd.to_numeric(self.genes.get(col), errors="coerce")
        if "rna_rank" in self.genes and self.genes.rna_rank.isna().all():
            self.genes["rna_rank"] = self.genes.rna_lfc.abs().rank(method="dense", ascending=False)
        self.loci = pd.DataFrame()
        self.transcripts = {}
        self.tags = {}
        path = path or os.environ.get("AG2_VIEWER_ANNOTATION")
        if path and Path(path).is_file() and not self.genes.empty:
            self.loci, self.transcripts, self.tags = annotation(str(path), Path(path).stat().st_mtime_ns,
                self.req.chromosome, tuple(sorted(set(self.genes.gene_id))))

    def item(self):
        kind, start, end = variant_span(self.req, self.edit, os.getenv("AG2_VIEWER_FASTA"))
        item = dict(case=self.entry[1], widget_id=self.entry, prediction=self, kind=kind, start=start, end=end,
                    chromosome=self.req.chromosome, condition_id=self.req.condition,
                    condition_label="camera-type eye" if self.req.condition==EYE else self.req.condition,
                    model=self.req.model, min_rna_abs_lfc=self.threshold, top_gene="—", lfc=np.nan)
        rna = self.genes.dropna(subset=["rna_lfc"])
        if not rna.empty:
            g = rna.loc[rna.rna_lfc.abs().idxmax()]
            item.update(top_gene=g.gene_name, lfc=g.rna_lfc)
        splice = self.genes.dropna(subset=["splicing_observed"])
        if not splice.empty:
            g = splice.loc[splice.splicing_observed.idxmax()]
            if g.gene_id in self.loci.index:
                item.update(splice_gene=g.gene_name, splice_id=g.gene_id, splice=g.splicing_observed,
                            strand=self.loci.loc[g.gene_id].strand, components=[g[c] for c in
                            ("SPLICE_SITES","SPLICE_SITE_USAGE","SPLICE_JUNCTIONS")])
        return item

    def _read_native(self, name):
        """Keep only relevant observed columns, never the whole decompressed matrix."""
        result = {}
        if not self.status.get(name, (False,))[0]:
            return result
        with np.load(io.BytesIO(self.cache.load(self.req, name)), allow_pickle=False) as data:
            meta = json.loads(str(data["metadata"]))
            for allele, info in meta["alleles"].items():
                if info["resolution"] != 1 or info["interval"] != [self.req.chromosome, self.req.start, self.req.end]:
                    raise ValueError("予測配列の座標または解像度を確認してください。")
                tracks = info["tracks"]
                indices = {i for i, track in enumerate(tracks) if track.get("imputation_mode") == "observed"
                           and (name == "SPLICE_SITES" or all(track.get(k) == v for k, v in ASSAY.items()))
                           and (name != "RNA_SEQ" or track.get("endedness") == "paired")}
                if indices:
                    matrix = data[allele]
                    result[allele] = tracks, {i: matrix[:, i].copy() for i in indices}
                    del matrix
        return result

    def signals(self, name, filters, positions, *, inserted=False):
        """Project native columns into the requested region. Missing tracks stay NaN."""
        if name not in self._native:
            self._native[name] = self._read_native(name)
        arrays = {key+"_"+a: np.full(len(positions), np.nan) for key in filters for a in ("REF","ALT")}
        for allele, (tracks, columns) in self._native[name].items():
            if inserted and allele == "REF":
                continue
            width = len(next(iter(columns.values())))
            if inserted:
                alt = positions - self.req.start - 1
                valid = (alt >= 0) & (alt < width)
            else:
                ref, alt, valid = self.edit.indices(positions, self.req.start, width)
            for key, fields in filters.items():
                col = track_column(tracks, fields)
                if col is None:
                    continue
                dst = arrays[key+"_"+allele]
                if allele == "REF":
                    dst[:] = columns[col][ref]
                else:
                    dst[valid] = columns[col][alt[valid]]
        return arrays

    def coverage(self, pos, strand, *, inserted=False):
        return self.signals("RNA_SEQ", {"rna_seq": {"strand":strand, "endedness":"paired", **ASSAY}},
                            pos, inserted=inserted)

    def splice_signals(self, pos, strand, *, inserted=False):
        # These three independent NPZ members dominate first display latency.
        missing = [name for name in ("RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE")
                   if name not in self._native and self.status.get(name, (False,))[0]]
        if len(missing) > 1:
            with ThreadPoolExecutor(max_workers=len(missing)) as pool:
                self._native.update(zip(missing, pool.map(self._read_native, missing), strict=True))
        signals = self.signals("SPLICE_SITES", {t: {"strand":strand, "splice_site_type":t}
                               for t in ("donor","acceptor")}, pos, inserted=inserted)
        signals.update(self.signals("SPLICE_SITE_USAGE", {"splice_site_usage":{"strand":strand,**ASSAY}},
                                    pos, inserted=inserted))
        signals.update(self.coverage(pos, strand, inserted=inserted))
        return signals

    def splice_frame(self, item, bounds):
        lo, hi = bounds
        pos = np.arange(max(lo,self.req.start+1), min(hi,self.req.end)+1, dtype=np.int64)
        signals = self.splice_signals(pos, item["strand"])
        return pd.DataFrame(signals,index=pd.Index(pos,name="position_1based"))

    def junctions(self,strand,lo,hi):
        rows = {}
        name = "SPLICE_JUNCTIONS"
        if self.status.get(name,(False,))[0]:
            with np.load(io.BytesIO(self.cache.load(self.req,name)), allow_pickle=False) as data:
                for allele, info in json.loads(str(data["metadata"]))["alleles"].items():
                    col = track_column(info["tracks"],ASSAY)
                    if col is None:
                        continue
                    for chrom, a, b, s, v in zip(data[allele+"_chromosome"], data[allele+"_start"],
                            data[allele+"_end"]+1, data[allele+"_strand"], data[allele][:,col],strict=True):
                        if chrom==self.req.chromosome and s==strand and max(self.req.start+1,lo)<=a<b<=min(self.req.end,hi):
                            rows.setdefault((a,b),{})[allele] = float(v)
        out = pd.DataFrame([dict(left=a,right=b, donor=a if strand=="+" else b,
                            acceptor=b if strand=="+" else a, **pair) for (a,b),pair in sorted(rows.items())],
                            columns=["left","right","donor","acceptor","REF","ALT"]).astype(float)
        out["ALT − REF"] = out.ALT-out.REF
        return out


ASSAY = {"data_source":"encode","Assay title":"total RNA-seq"}


def track_column(tracks, fields):
    matches = [i for i,t in enumerate(tracks) if t.get("imputation_mode")=="observed"
               and all(t.get(k)==v for k,v in fields.items())]
    if len(matches)>1:
        raise ValueError("複数のトラックが一致しました。個別トラックを確認してください。")
    return matches[0] if matches else None
