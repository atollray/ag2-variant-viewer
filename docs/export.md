# 保存済み予測の一括書き出し

[README に戻る](../README.md) · [図の読み方](plots.md) · [旧カタログの形式](legacy-catalog.md)

**Export** で保存済みの全件・一覧からの選択・Get prediction の選択行・読み込み中の run から対象を選びます。旧カタログを指定するとそのデータも一覧に加わります。変異名が同じでも条件や窓が違う予測は別々に出力します。未取得の変異を含めても API は呼びません。未登録の対象は Get prediction で取得・登録し、同じ出力先で再実行してください。

## 画面を開かずに書き出す

リポジトリのルートで実行します。出力先はリポジトリ外の専用フォルダにします。

**登録済みの全件**から、遺伝子全体の Splicing 差分を1件につき1枚出力します。

```shell
python -m ag2viewer export --output ../figures
```

**閾値を超えた候補**に絞り、Splicing・RNA 一覧・被覆を出力します。run と summary のパスは手元のものに置き換えます。

```shell
python -m ag2viewer export --output ../review --run ../run --summary ../summary --targets hits --plots splicing rna coverage --regions gene focus variant --modes delta alleles --workers 2
```

**旧カタログの1件**を変異 ID で選びます。

```shell
python -m ag2viewer export --output ../prepared --catalog ../catalog.json --case example
```

## オプション

| オプション | 動作 |
|---|---|
| `--cache-dir` | 登録済み SQLite のあるディレクトリ。未指定なら画面と同じ場所を読み取り専用で開きます。 |
| `--run`、`--summary`、`--targets` | run から全件 `all`、レビュー対象 `review`、閾値通過全件 `hits` を選択。後二者は summary が必要です。図のスコア・注釈は登録済みの情報を使用します。別の summary に変更した場合は先に再登録してください。 |
| `--catalog`、`--case` | CLI で旧カタログだけを処理するには `--catalog` を明示します。`--case` は変異 ID で絞り込み、複数回指定できます。 |
| `--plots` | `splicing` は自動選択した転写産物の統合図、`rna` は閾値通過一覧・位置図、`coverage` は RNA 首位遺伝子の既定転写産物の被覆図です。 |
| `--regions` | `gene` は遺伝子全体、`focus` は注目部位周辺（Splicing のみ）、`variant` は変異周辺。RNA 一覧は1件に1枚です。 |
| `--modes`、`--labels` | Splicing は `delta`（ALT − REF）、`alleles`（REF / ALT）を複数指定できます。数値は `auto`、`all`、`none` から1つ選びます。 |
| `--scale`、`--workers` | Plotly の幅は1200 px × 倍率1〜3（既定2）。RNA 一覧は160 dpi固定。画像化の並列数は1〜4（既定1）。1でも次の図の準備と画像化を並行します。増やすとブラウザのメモリ使用量も増加します。 |

`--case` は登録済み予測や run にも使えます。同じ ID の条件や窓が複数あればそれぞれ出力されます。`rna` には RNA 閾値と通過遺伝子の注釈、`coverage` には RNA 首位遺伝子の注釈と転写産物が必要です。

## 画像化に使うブラウザ

Plotly の PNG 化には Playwright とブラウザを使用します。Windows では既存の Edge、Chrome、Playwright の Chromium の順に試します。ほかの OS では Chromium、Chrome の順です。必要なら同じ仮想環境で `python -m playwright install chromium` を初回に実行します。`AG2_VIEWER_BROWSER` を `msedge` または `chrome` にすると指定したブラウザだけを使います。画像化はローカルの Plotly.js とオフラインのブラウザページで行います。

## 出力と再開

空のフォルダか、この機能で作成した出力先を使います。画面を別ホストで起動している場合はそのホスト上に保存されます。長時間の一括出力には CLI が便利です。

- `index.html` で変異・遺伝子・転写産物 ID の検索、図の絞り込み、原寸 PNG の表示ができます。画像と一緒にフォルダごと保管してください。
- `manifest.tsv` に対象、条件、図の設定、転写産物の表示順、処理結果と PNG のハッシュを記録します。閾値通過0件の RNA 一覧は `skipped`、未登録・注釈不足などは `error` です。`errors.tsv` は失敗のみを収録し、ほかの図の処理を続けます。エラーを含むと CLI は終了コード1を返します。
- PNG ごとに完了記録を JSON で保存します。中断後は同じコマンドで再開できます。登録内容、出力データの記録、外部ファイルの場所・サイズ・更新時刻、描画設定と PNG のハッシュを確認し、完成済み画像を再利用します。強制再生成には `--force` を使います。各回の HTML・TSV はその回の対象で更新し、過去の別設定の画像は残ります。
- 出力には変異 ID・座標・遺伝子名が含まれます。リポジトリ外の研究用フォルダに保存し、共有前に内容を確認してください。
