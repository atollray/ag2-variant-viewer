"""Offline command line image export."""

import argparse
import sys
from pathlib import Path

from filelock import Timeout

from .cache import Cache, cache_directory
from .catalog import prepared_catalog
from .export import export
from .figures import Options
from .run import read_run
from .sources import Target, run_targets, saved_targets


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m ag2viewer")
    sub = parser.add_subparsers(required=True)
    cmd = sub.add_parser("export", help="保存済み予測を PNG に一括出力（API 呼び出しなし）")
    cmd.add_argument("--output", type=Path, required=True, help="専用の出力ディレクトリ")
    source = cmd.add_mutually_exclusive_group()
    source.add_argument("--catalog", type=Path, help="旧カタログのみを出力")
    source.add_argument("--run", type=Path, help="保存済みの対象を scorer run から指定")
    cmd.add_argument("--summary", type=Path)
    cmd.add_argument("--targets", choices=["all", "review", "hits"], default="all")
    cmd.add_argument("--case", action="append", help="変異 ID（複数指定可）")
    cmd.add_argument("--cache-dir", type=Path, default=cache_directory())
    cmd.add_argument("--plots", nargs="+", choices=["splicing", "rna", "coverage"], default=["splicing"])
    cmd.add_argument("--regions", nargs="+", choices=["gene", "focus", "variant"], default=["gene"])
    cmd.add_argument("--modes", "--mode", nargs="+", choices=["delta", "alleles"], default=["delta"])
    cmd.add_argument("--labels", choices=["auto", "all", "none"], default="auto")
    cmd.add_argument("--workers", type=int, choices=range(1, 5), default=1)
    cmd.add_argument("--scale", type=int, choices=[1, 2, 3], default=2)
    cmd.add_argument("--force", action="store_true", help="完成済みの対象も再出力")
    args = parser.parse_args(argv)
    if not args.run and (args.summary or args.targets != "all"):
        cmd.error("--summary と --targets review/hits には --run が必要です。")
    opts = Options(
        tuple(args.plots),
        tuple(args.regions),
        tuple(args.modes),
        args.labels,
        args.scale,
        args.workers,
        not args.force,
    )

    def log(done, total, row):
        print(
            f"{done}/{total}  {row['case']}  {row['panel']}  {row['status']}  {row.get('message', '')}",
            flush=True,
        )

    try:
        if not args.catalog and not (args.cache_dir.expanduser() / "predictions.sqlite3").is_file():
            cmd.error("保存済みの予測がありません。--cache-dir または --catalog を確認してください。")
        cache = None if args.catalog else Cache(args.cache_dir.expanduser(), read_only=True)
        if args.run:
            targets = list(run_targets(read_run(args.run, args.summary), args.targets))
        elif args.catalog:
            targets = [
                Target(case, item["condition_id"], prepared=item)
                for case, item in prepared_catalog(args.catalog).items()
            ]
        else:
            targets = saved_targets(cache, {})
        if args.case:
            wanted = set(args.case)
            targets = [t for t in targets if t.case in wanted]
            if wanted - {t.case for t in targets}:
                cmd.error("指定された変異 ID の一部が対象一覧にありません。")
        rows = export(cache, targets, opts, args.output, log)
    except Timeout:
        cmd.error("同じ出力先を使用中です。")
    except (OSError, ValueError, KeyError) as exc:
        cmd.error(str(exc))
    print(args.output.expanduser().resolve() / "index.html")
    return int(any(row["status"] == "error" for row in rows))


if __name__ == "__main__":
    sys.exit(main())
