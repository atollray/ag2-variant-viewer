# ag2-variant-viewer

[ag2-variant-scorer](https://github.com/atollray/ag2-variant-scorer) で採点したヒト GRCh38 の変異を選び、AlphaGenome 2 の詳細予測を図で確認するローカル用 Streamlit アプリです。

| 目的 | 開く画面 |
| --- | --- |
| Scorer の結果から詳細予測を取得する | **Get prediction** |
| 遺伝子の順位や RNA-seq 被覆を見る | **RNA_SEQ gene** |
| REF と ALT の接合やスプライス部位を比較する | **Splicing** |
| 保存済みの予測から PNG と検索用の一覧を作る | **Export** |

## 起動する

新規取得する場合は、起動前に API キーを環境変数 `ALPHA_GENOME_API_KEY` または `~/.config/alphagenome/api_key.txt` に設定します。Scorer の環境変数 `ALPHAGENOME_API_KEY` とは表記が異なります。

Python 3.12 の仮想環境を有効にし、リポジトリのルートで実行します。

```shell
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

**登録済みの予測**は目的の画面で変異を選ぶだけで開けます。閲覧と書き出しに API キーは不要です。

## Scorer の結果から1件開く

Scorer の公開例（APOL4）で RNA の順位を見て、被覆図を保存します。**run** は採点結果のフォルダ、**summary** は同じ run から作った遺伝子・条件別の集計フォルダです。

### 1. 必要なファイルを揃える

| 目的 | 必要なもの |
| --- | --- |
| 詳細予測の取得 | run。公開例では `runs/apol4` |
| RNA の順位表 | さらに `RNA_SEQ` を含む summary。公開例では `runs/apol4-genes` |
| 遺伝子の位置・被覆図・転写産物 | さらに [GENCODE v46 注釈（GRCh38・Feather）](https://storage.googleapis.com/alphagenome/reference/gencode/hg38/gencode.v46.annotation.gtf.gz.feather) をローカルに保存 |
| Splicing 統合図 | スプライシング3種を採点した run、`splicing_observed` の値がある遺伝子別 summary、上記注釈、対応する詳細予測 |

summary は Scorer の `summarize --gene-conditions` または `--review-policy` で作ります。通常の `summarize` だけでは Viewer 用のファイルが揃いません。

<details>
<summary>summary を作成し、run との組み合わせを確認する</summary>

Scorer のリポジトリで、採点済みの公開例から新しいフォルダへ集計します。

```shell
ag2-variant-scorer summarize --run-dir runs/apol4 --output-dir runs/apol4-genes --gene-conditions
```

- run には `request.json`、`variants.tsv`、`requests.tsv` と、作成された場合は `rejected.tsv` が必要です。
- summary には `summary.json`、`gene_conditions.tsv`、`review_pairs.tsv` が必要です。run の記録と一致しない場合は同じ run から集計し直します。

</details>

### 2. 対象を選んで取得する

1. **Get prediction** で run、summary、注釈の絶対パスを指定し、**run を開く** を押します。
2. 閾値を設けていない公開例では **run の全変異・条件** を選びます。表の下で `apol4` と条件・予測窓を確認します。
3. 公開例では **取得する出力** に `RNA_SEQ` だけを残します。Splicing 統合図を作る場合は既定の4出力を選びます。

**未取得の予測を取得** を押すと、未取得分の変異の位置・REF・ALT、モデル、条件、予測窓を AlphaGenome API に送ります。登録後に **RNA_SEQ gene で開く** を押します。

<details>
<summary>レビュー候補を絞る・複数件をまとめて取得する</summary>

一覧は変異・条件・予測窓ごとに1行です。保存済みの列は4出力のうち保存できた数です。

| 選択範囲 | 表示対象 |
| --- | --- |
| レビュー対象 | 件数制限内の候補 |
| 閾値を超えた全候補 | 制限外も含む候補 |
| run の全変異・条件 | スコアが0行の組も含む採点完了分 |

summary があると最大の絶対 RNA LFC に対応する符号付きの値、最大の統合スプライシングスコア、各遺伝子を確認できます。表の左端で複数行を選び、**該当遺伝子の詳細** で選別理由を確認します。

取得は選択順に進み、失敗しても次の対象を処理します。再実行時は保存済みの出力を再利用します。**取得状況・詳細を確認する対象** で開く1件を選びます。

</details>

## 図を読む

**RNA_SEQ gene** では、絶対 LFC の大きい順に遺伝子が並びます。順位表のセルをクリックすると選択した遺伝子の位置が表示されます。対応する注釈があれば RNA-seq 被覆とエクソン別の集計を確認できます。

**Splicing** では、接合、部位の確率・使用率、RNA-seq 被覆を同じ横軸で比較します。遺伝子全体・注目部位・変異周辺を切り替えられます。

| 既定の ALT − REF 表示 | 読み方 |
| --- | --- |
| Donor・Acceptor・部位使用率 | ALT から REF を引いた差。▲ Gain と ▼ Loss は部位の予測確率の最大増加・最大減少 |
| RNA-seq 被覆 | どちらの表示モードでも REF は青破線、ALT は赤実線。各アレルの予測値を表示 |

Gain だけでは新しい接合の成立を判断できません。条件や鎖に対応するトラックがない場合や、挿入内の REF・差分は欠測です。[接合弧・ピーク・挿入座標の読み方](docs/plots.md)

<details>
<summary>表示する転写産物を変える</summary>

**Splicing** の **転写産物** で追加・削除できます。範囲を変えても選択は維持され、**推奨に戻す** で初期状態に戻ります。★ は MANE Select です。表示する転写産物を変えても予測弧や遺伝子別スコアは変わりません。

</details>

## 画像を書き出す

**Export** は保存済みの予測を使います。未取得分の API 呼び出しはありません。被覆図と Splicing の PNG 化には Playwright と対応ブラウザが必要です。

1. **出力対象** で **一覧から選択** を選び、登録した `apol4` を指定します。
2. **出力する図** を **RNA 首位遺伝子の被覆** だけにします。既定は **Splicing** です。
3. リポジトリ外の空のフォルダを指定し、**一括書き出し** を押します。

画面を開かずに同じ変異 ID の被覆図を出力する場合は、Viewer のルートで実行します。

```shell
python -m ag2viewer export --case apol4 --plots coverage --output ../apol4-figures
```

`index.html` で画像を検索し、失敗分は `errors.tsv` で確認します。中断後は同じコマンドで再開できます。[出力対象・CLI オプション・再開条件](docs/export.md)

<details>
<summary>PNG 用ブラウザを準備する</summary>

対応ブラウザがない場合は同じ仮想環境で `python -m playwright install chromium` を実行します。Edge または Chrome に固定するには `AG2_VIEWER_BROWSER` を `msedge` または `chrome` に設定します。

</details>

## ローカルデータとライセンス

予測・アレル配列・トラック情報・登録済みのスコアはユーザー別の SQLite に保存されます。注釈は登録時の場所に残してください。後から summary や注釈を追加・変更した場合は **Get prediction** で再登録します。

キー、run、キャッシュ、出力はリポジトリ外で管理してください。画像や一覧には変異 ID・座標・遺伝子名が含まれます。共有前に内容を確認してください。

<details>
<summary>保存場所を確認し、入力欄の初期値を設定する</summary>

保存先は Windows では `%LOCALAPPDATA%/ag2-variant-viewer`、それ以外では `$XDG_CACHE_HOME/ag2-variant-viewer` または `~/.cache/ag2-variant-viewer` です。モデル・SDK 版・条件・窓・変異が同じ場合、候補名が異なっても出力単位で再利用します。

| 環境変数 | 指定するもの |
| --- | --- |
| `AG2_VIEWER_CACHE_DIR` | SQLite の保存フォルダ |
| `AG2_VIEWER_RUN` / `AG2_VIEWER_SUMMARY` | run / summary の初期値 |
| `AG2_VIEWER_ANNOTATION` | GENCODE v46 注釈 |
| `AG2_VIEWER_FASTA` | タンデム重複の確認に使う索引付き GRCh38 FASTA |

</details>

[旧カタログの読み込みと形式](docs/legacy-catalog.md) · [Apache License 2.0](LICENSE)
