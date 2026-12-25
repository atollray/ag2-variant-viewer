"""One transactional, local cache shared across restarts and scorer runs."""
import hashlib
import json
import os
import sqlite3
from contextlib import closing
from dataclasses import asdict
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

from filelock import FileLock

from .run import OUTPUTS, Request

SDK_VERSION = version("alphagenome")


def cache_directory():
    override = os.environ.get("AG2_VIEWER_CACHE_DIR")
    if override:
        return Path(override).expanduser()
    parent = os.environ.get("LOCALAPPDATA") or os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(parent) / "ag2-variant-viewer"


def identity(request: Request):
    record = json.dumps({"format": 1, "sdk_version": SDK_VERSION, **asdict(request)},
                        sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(record.encode()).hexdigest(), record


class Cache:
    def __init__(self, directory, *, read_only=False):
        self.directory = Path(directory)
        self.db = self.directory / "predictions.sqlite3"
        self.read_only = read_only
        if read_only:
            if not self.db.is_file():
                raise FileNotFoundError(self.db)
            return
        self.directory.mkdir(parents=True, exist_ok=True, mode=0o700)
        with closing(self.connect()) as conn, conn:
            conn.execute("""CREATE TABLE IF NOT EXISTS library (
                id TEXT, variant TEXT, genes TEXT, cutoff REAL, annotation TEXT,
                PRIMARY KEY(id, variant))""")
            conn.execute("""CREATE TABLE IF NOT EXISTS requests (
                id TEXT PRIMARY KEY, specification TEXT NOT NULL)""")
            conn.execute("""CREATE TABLE IF NOT EXISTS outputs (
                id TEXT, output TEXT, fetched TEXT NOT NULL, digest TEXT, payload BLOB,
                PRIMARY KEY(id, output), FOREIGN KEY(id) REFERENCES requests(id))""")

    def connect(self):
        if self.read_only:
            return sqlite3.connect(self.db.resolve().as_uri() + "?mode=ro", uri=True, timeout=60)
        return sqlite3.connect(self.db, timeout=60)

    def status(self, request):
        key, _ = identity(request)
        with closing(self.connect()) as conn:
            return {name: (digest is not None, fetched) for name, digest, fetched in conn.execute(
                "SELECT output, digest, fetched FROM outputs WHERE id=?", (key,))}

    def output_counts(self):
        """Count available and absent outputs without reading prediction blobs."""
        with closing(self.connect()) as conn:
            return {key: (stored, total - stored) for key, stored, total in conn.execute(
                "SELECT id, COUNT(digest), COUNT(*) FROM outputs GROUP BY id")}

    def ensure(self, request, outputs, fetch):
        names = tuple(dict.fromkeys(outputs))
        if not names or not set(names) <= set(OUTPUTS):
            raise ValueError("Unknown or empty output selection")
        key, specification = identity(request)
        with FileLock(str(self.directory / (key + ".lock")), timeout=300):
            present = self.status(request)
            missing = tuple(name for name in names if name not in present)
            if not missing:
                return ()
            result = fetch(request, missing)
            if set(result) != set(missing):
                raise ValueError("Incomplete prediction response")
            now = datetime.now(timezone.utc).isoformat(timespec="seconds")
            with closing(self.connect()) as conn, conn:
                conn.execute("INSERT OR IGNORE INTO requests VALUES (?,?)", (key, specification))
                for name in missing:
                    data = result[name]
                    digest = hashlib.sha256(data).hexdigest() if data is not None else None
                    conn.execute("INSERT INTO outputs VALUES (?,?,?,?,?)", (key, name, now, digest, data))
            return missing

    def load(self, request, name):
        key, _ = identity(request)
        with closing(self.connect()) as conn:
            row = conn.execute("SELECT digest,payload FROM outputs WHERE id=? AND output=?", (key, name)).fetchone()
        if row is None:
            raise KeyError(name)
        digest, data = row
        if data is not None and hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Cached prediction failed its integrity check")
        return data

    def register(self, req, variant, genes, cutoff, annotation):
        key, _ = identity(req)
        with closing(self.connect()) as conn, conn:
            conn.execute("""INSERT INTO library VALUES (?,?,?,?,?)
                ON CONFLICT(id,variant) DO UPDATE SET
                genes=COALESCE(excluded.genes,library.genes),
                cutoff=CASE WHEN excluded.genes IS NULL THEN library.cutoff ELSE excluded.cutoff END,
                annotation=COALESCE(excluded.annotation,library.annotation)""",
                (key, variant, genes, cutoff, annotation or None))
        return (key, variant)

    def library(self):
        with closing(self.connect()) as conn:
            return [(key, variant, json.loads(spec)["condition"]) for key, variant, spec in conn.execute(
                "SELECT id,variant,specification FROM library JOIN requests USING(id) ORDER BY library.rowid")]

    def export_metadata(self, entry):
        """Read output revisions and score provenance without touching the prediction blobs."""
        with closing(self.connect()) as conn:
            row = conn.execute("""SELECT specification,genes,cutoff,annotation FROM library
                JOIN requests USING(id) WHERE id=? AND variant=?""", entry).fetchone()
            if row is None:
                raise KeyError("No saved prediction")
            outputs = conn.execute("SELECT output,digest,fetched FROM outputs WHERE id=? ORDER BY output",
                                   (entry[0],)).fetchall()
        spec, genes, cutoff, annotation = row
        return json.loads(spec), (genes, cutoff, outputs), annotation

    def saved(self, entry):
        with closing(self.connect()) as conn:
            spec, genes, cutoff, annotation = conn.execute(
                """SELECT specification,genes,cutoff,annotation FROM library JOIN requests USING(id)
                   WHERE id=? AND variant=?""", entry).fetchone()
        data = json.loads(spec)
        req = Request(**{k: data[k] for k in Request.__dataclass_fields__})
        if identity(req)[0] != entry[0]:
            raise ValueError("取得時の SDK バージョンが現在と異なります。")
        return req, json.loads(genes) if genes else [], cutoff, annotation
