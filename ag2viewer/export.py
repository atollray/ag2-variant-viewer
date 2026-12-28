"""Bounded local image export with a durable receipt per finished panel."""

import csv
import hashlib
import io
import json
import os
import re
import tempfile
from collections import deque
from contextlib import ExitStack
from html import escape
from pathlib import Path

import plotly
from filelock import FileLock

from .coverage import NoCoverage
from .figures import Figures, NoPassingGenes
from .render import BrowserUnavailable, RenderWorker
from .sources import digest
from .splicing import MODES, REGIONS, NoTrackData

# Bump when selection, coordinates or visual defaults change.
EXPORT_VERSION = 2
# Only delta panels changed when RNA coverage switched to the two native values.
DELTA_VERSION = 3
FIELDS = (
    "case",
    "condition",
    "window",
    "model",
    "source",
    "annotation",
    "panel",
    "gene",
    "transcripts",
    "labels",
    "scale",
    "version",
    "revision",
    "status",
    "message",
    "file",
    "sha256",
)


def atomic(path, data):
    file = tempfile.NamedTemporaryFile(dir=path.parent, delete=False)
    try:
        with file:
            file.write(data)
        os.replace(file.name, path)
    finally:
        Path(file.name).unlink(missing_ok=True)


def directory(root):
    root = Path(root).expanduser().resolve()
    root.mkdir(parents=True, exist_ok=True)
    marker = root / ".ag2-export"
    if not marker.exists():
        if any(root.iterdir()):
            raise ValueError("空のフォルダまたは既存の AG2 出力先を指定してください。")
        marker.write_text("ag2-variant-viewer\n", encoding="utf-8")
    elif marker.read_text(encoding="utf-8") != "ag2-variant-viewer\n":
        raise ValueError("出力先の識別ファイルを確認してください。")
    return root


def artifact(root, row):
    slug = re.sub(r"[^a-zA-Z0-9_-]", "_", row["case"])[:42] or "variant"
    folder = root / f"v_{slug}_{row['revision'][:16]}"
    if folder.resolve().parent != root:
        raise ValueError("出力先を確認してください。")
    folder.mkdir(exist_ok=True)
    return folder / f"{row['panel']}_{digest(row)[:16]}.png"


def completed(path, row):
    try:
        record = json.loads(path.with_suffix(".json").read_text(encoding="utf-8"))
        if not isinstance(record, dict) or not all(record.get(k) == v for k, v in row.items()):
            return None
        if path.is_symlink() or hashlib.sha256(path.read_bytes()).hexdigest() != record.get("sha256"):
            return None
        return dict(
            row,
            file=path.relative_to(path.parent.parent).as_posix(),
            gene=record["gene"],
            transcripts=record["transcripts"],
            sha256=record["sha256"],
            status="reused",
        )
    except (OSError, KeyError, ValueError):
        return None


def panel_title(name):
    if name == "rna":
        return "RNA 閾値通過一覧"
    kind, region, *mode = name.split("_")
    parts = ["Splicing" if kind == "splicing" else "RNA 被覆", REGIONS[region]]
    if mode:
        parts.append(MODES[mode[0]])
    return " / ".join(parts)


def report(root, rows):
    for name, records in (("manifest", rows), ("errors", [r for r in rows if r["status"] == "error"])):
        buf = io.StringIO()
        writer = csv.DictWriter(buf, FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
        atomic(root / f"{name}.tsv", buf.getvalue().encode("utf-8-sig"))
    skipped = sum(r["status"] == "skipped" for r in rows)
    errors = sum(r["status"] == "error" for r in rows)
    options = "".join(
        f'<option value="{p}">{panel_title(p)}</option>' for p in dict.fromkeys(row["panel"] for row in rows)
    )
    html = [
        """<!doctype html><html lang="ja"><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>AG2 · 画像一覧</title><style>
body{font:15px system-ui;color:#17334b;background:#f3f6f9;margin:3vw}
main{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(440px,100%),1fr));gap:18px}
article{background:white;border:1px solid #dbe4ec;padding:18px;overflow-wrap:anywhere}
h1{font-size:24px}h2{font-size:17px;margin:0 0 5px}p{color:#52697d;margin:6px 0 12px}
input,select{padding:9px 12px;border:1px solid #bac9d7;border-radius:5px;background:white;
font:inherit;color:inherit;margin:0 10px 14px 0}input{width:min(350px,85%)}select{max-width:95%}
details{margin:12px 0}summary{cursor:pointer}summary,output{font-size:14px;color:#52697d}
img{display:block;width:100%}b{color:#a43d32}small{color:#317b75}
</style><h1>AG2 · 画像一覧</h1>""",
        f"<p>出力 {len(rows) - errors - skipped} 枚　対象外 {skipped} 件　失敗 {errors} 件</p>",
        '<input type="search" id="query" placeholder="変異・遺伝子・転写産物 ID を検索" aria-label="検索">',
        f'<select id="filter" aria-label="図の種類"><option value="">すべての図</option>{options}</select>',
        '<output id="count"></output><main>',
    ]
    notes = []
    for row in rows:
        title = " · ".join(filter(None, (row["case"], row.get("gene"))))
        caption = "　".join(filter(None, (row["condition"], row["window"], row.get("model"))))
        panel = row["panel"]
        if row["status"] in ("error", "skipped"):
            status = "失敗" if row["status"] == "error" else "対象外"
            notes.append(f"<p>{status}　{escape(title)}　{panel_title(panel)}　{escape(row['message'])}</p>")
            continue
        html.append(
            f'<article data-panel="{panel}"><small>{panel_title(panel)}</small>'
            f"<h2>{escape(title)}</h2><p>{escape(caption)}</p>"
        )
        link = escape(row["file"])
        html.append(
            f'<a href="{link}"><img alt="{escape(title)}" loading="lazy" src="{link}"></a>'
            f"<small>{escape(row['transcripts'].replace(',', ' · '))}</small>"
        )
        html.append("</article>")
    html.append("</main>")
    if notes:
        html.append(f"<details><summary>対象外・失敗の詳細（{len(notes)} 件）</summary>")
        html.extend(notes)
        html.append("</details>")
    html.append("""<script>
const query=document.getElementById('query'), menu=document.getElementById('filter');
const cards=Array.from(document.querySelectorAll('article'), el=>[el,el.textContent.toLowerCase()]);
function update() {
  const text=query.value.trim().toLowerCase();
  let n=0;
  for (const [el,keywords] of cards) {
    el.hidden=!!((menu.value && el.dataset.panel!==menu.value) || !keywords.includes(text));
    if (!el.hidden) n++;
  }
  document.getElementById('count').textContent=n+' 枚を表示';
}
query.oninput=menu.onchange=update;
update();
</script></html>""")
    atomic(root / "index.html", "".join(html).encode("utf-8"))


def export(cache, targets, options, output, progress=None):
    panels = options.panels()
    targets = list(targets)
    if not targets:
        raise ValueError("対象がありません。")
    root = directory(output)
    with FileLock(str(root / ".export.lock"), timeout=0), ExitStack() as stack:
        workers = []
        for _ in range(options.workers):
            worker = RenderWorker()
            stack.callback(worker.close)
            workers.append(worker)
        rows = []
        order = {}
        pending = deque()
        total = len(targets) * len(panels)

        def record(row):
            rows.append(row)
            if progress:
                progress(len(rows), total, row)

        def failed(row, exc):
            # Do not put exception payloads, sequences or local paths in the report.
            if isinstance(exc, NoPassingGenes):
                record(dict(row, status="skipped", message=str(exc)))
                return
            reason = (
                str(exc)
                if isinstance(exc, (NoCoverage, NoTrackData, BrowserUnavailable))
                else type(exc).__name__
            )
            record(dict(row, status="error", message=reason))

        def finish():
            path, row, future = pending.popleft()
            try:
                data = future.result()
                if not data.startswith(b"\x89PNG\r\n\x1a\n"):
                    raise ValueError("Invalid PNG")
                atomic(path, data)
                result = dict(
                    row,
                    file=path.relative_to(root).as_posix(),
                    status="written",
                    sha256=hashlib.sha256(data).hexdigest(),
                )
                atomic(path.with_suffix(".json"), json.dumps(result, ensure_ascii=False).encode())
            except Exception as exc:
                failed(row, exc)
            else:
                record(result)

        for target in targets:
            try:
                metadata = target.metadata(cache)
            except Exception as exc:
                order.setdefault((target.case, target.key, target.window), len(order))
                if isinstance(exc, KeyError):
                    exc = NoTrackData("未登録です。Get prediction で取得・登録してください。")
                for panel in panels:
                    failed(
                        dict(
                            case=target.case,
                            condition=target.condition,
                            source=target.key,
                            window=target.window,
                            panel=panel.name,
                        ),
                        exc,
                    )
                continue
            order.setdefault((target.case, metadata["source"], metadata["window"]), len(order))
            figures = None
            for panel in panels:
                row = dict(
                    metadata,
                    panel=panel.name,
                    version=f"{DELTA_VERSION if panel.mode == 'delta' else EXPORT_VERSION}/plotly-{plotly.__version__}",
                    labels=options.labels if panel.kind == "splicing" else "",
                    scale=options.scale if panel.kind != "rna" else "160dpi",
                )
                try:
                    path = artifact(root, row)
                    existing = completed(path, row) if options.resume else None
                    if existing:
                        record(existing)
                        continue
                    if figures is None:
                        figures = Figures(target.item(cache))
                    payload, gene, ids = figures.build(panel, options.labels)
                    row.update(gene=gene, transcripts=",".join(ids))
                except Exception as exc:
                    failed(row, exc)
                    continue
                if len(pending) == len(workers):
                    finish()
                worker = workers.pop(0)
                workers.append(worker)
                pending.append((path, row, worker.submit(payload, options.scale)))
            del figures
        while pending:
            finish()
        panel_order = {panel.name: i for i, panel in enumerate(panels)}
        rows.sort(key=lambda r: (order[(r["case"], r["source"], r["window"])], panel_order[r["panel"]]))
        report(root, rows)
        return rows
