# ag2-variant-viewer

保存済みの AlphaGenome 2 予測を閲覧するローカル用 Streamlit アプリです。GRCh38 の欠失・タンデム重複について、同じ変異を2つの画面で確認できます。

- **RNA_SEQ gene** — 遺伝子別スコア順位表、閾値を超えた遺伝子と変異の位置図、選択した遺伝子の RNA-seq 被覆とエクソン別集計。順位表のセルをクリックすると位置図が切り替わります。
- **Splicing** — 転写産物、REF・ALT の接合、donor・acceptor 確率、部位使用率、RNA-seq 被覆を共通の参照座標で表示します。全体・注目部位・変異周辺を切り替え、図や表を保存できます。

## 起動

Python 3.12 の仮想環境で以下を実行します。

```shell
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

表示データは各自の端末で管理します。環境変数 `AG2_VIEWER_CATALOG` にローカルのカタログ JSON のパスを設定してから起動してください。未設定の状態でも起動し、設定方法を表示します。閲覧に API キーは不要です。

## 保存済みデータの形式

カタログは1条件・1モデルの JSON オブジェクトです。共通項目は `condition_id`（スコア表の条件 ID）、`condition_label`（図にも使う英語名）、`model`、`min_rna_abs_lfc`（絶対 LFC の閾値）、`variants`（変異の配列）です。パスはカタログの場所を基準にした相対パスまたは絶対パスで指定します。

| 各変異の項目 | 内容 |
|---|---|
| `case`, `kind`, `chromosome`, `start`, `end` | 一意の文字列 ID、`SV_DEL` または `SV_DUP`、染色体、欠失または重複元の区間（1-based、両端を含む） |
| `top_gene`, `lfc` | 最大絶対 RNA_SEQ LFC の遺伝子名と符号付きスコア |
| `splice_gene`, `splice_id`, `strand`, `splice`, `components` | スプライシング対象の遺伝子名・ID・鎖・統合値と、部位・使用率・接合の順の3成分 |
| `scores_file` | 遺伝子別 TSV。必須列は `input_id, requested_condition, scored_interval, gene_id, gene_name, rna_lfc, rna_rank, rna_track, rna_record`。変異と条件ごとに予測窓は1つ。窓は scorer 形式の `chrom:start-end:.`（0-based 半開区間） |
| `directory` | `gene-loci.tsv`（`gene_id, chromosome, start1, end1, strand`）、`transcripts.json`（遺伝子 ID → 転写産物 ID → 昇順のエクソン区間）、`observed-rna.npz` を置く場所。注釈は GENCODE v46、1-based 閉区間 |
| `tracks_directory` | `tracks.npz` と `junctions.json` を置く場所。変異周辺に別の保存範囲がある場合は `sv-region/` に同形式で配置 |

RNA 被覆 NPZ のキーは `REF+`、`REF-`、`ALT+`、`ALT-` です。予測窓の先頭から各アレル配列上に並ぶ、鎖別の observed ENCODE total RNA-seq paired-end の1 bp 値を使います。

スプライシング NPZ は連続する1-based 参照座標 `pos` と、`donor`、`acceptor`、`splice_site_usage`、`rna_seq` の各 `_REF`・`_ALT` 配列を持ちます。ALT は参照座標に整列済みで、欠失区間は欠測、タンデム重複は第1コピーを表示します。接合 JSON は `left, right, donor, acceptor, REF, ALT` を持つレコードの配列で、座標は1-based のエクソン側の端、未取得のアレル値は `null` です。

## ライセンス

[Apache License 2.0](LICENSE)
