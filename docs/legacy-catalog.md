# 旧カタログの読み込みと形式

[README に戻る](../README.md) · [一括書き出し](export.md)

従来の準備済みデータを使う場合だけ、画面では `AG2_VIEWER_CATALOG`、CLI では `--catalog` に JSON のパスを指定します。Get prediction で登録した予測は SQLite から直接読み込めます。

## カタログ JSON

カタログは1条件・1モデルの JSON オブジェクトです。共通項目は `condition_id`（スコア表の条件 ID）、`condition_label`（図にも使う英語名）、`model`、`min_rna_abs_lfc`（絶対 LFC の閾値）、`variants`（変異の配列）です。パスはカタログの場所を基準にした相対パスまたは絶対パスで指定します。

| 各変異の項目 | 内容 |
|---|---|
| `case`, `kind`, `chromosome`, `start`, `end` | 一意の文字列 ID、`SV_DEL` または `SV_DUP`、染色体、欠失または重複元の区間（1-based、両端を含む） |
| `top_gene`, `lfc` | 最大絶対 RNA_SEQ LFC の遺伝子名と符号付きスコア |
| `splice_gene`, `splice_id`, `strand`, `splice`, `components` | スプライシング対象の遺伝子名・ID・鎖・統合値と、部位・使用率・接合の順の3成分 |
| `scores_file` | 遺伝子別 TSV。必須列は `input_id, requested_condition, scored_interval, gene_id, gene_name, rna_lfc, rna_rank, rna_track, rna_record`。変異と条件ごとに予測窓は1つ。窓は scorer 形式の `chrom:start-end:.`（0-based 半開区間） |
| `directory` | `gene-loci.tsv`（`gene_id, chromosome, start1, end1, strand`）、`transcripts.json`（遺伝子 ID → 転写産物 ID → 昇順のエクソン区間）、`observed-rna.npz` を置く場所。注釈は GENCODE v46、1-based 閉区間 |
| `tracks_directory` | `tracks.npz` と `junctions.json` を置く場所。変異周辺に別の保存範囲がある場合は `sv-region/` に同形式で配置 |

## RNA 被覆とスプライシングの配列

RNA 被覆 NPZ のキーは `REF+`、`REF-`、`ALT+`、`ALT-` です。予測窓の先頭から各アレル配列上に並ぶ、鎖別の observed ENCODE total RNA-seq paired-end の1 bp 値を使います。

スプライシング NPZ は連続する1-based 参照座標 `pos` と、`donor`、`acceptor`、`splice_site_usage`、`rna_seq` の各 `_REF`・`_ALT` 配列を持ちます。ALT は参照座標に整列済みで、欠失区間は欠測、タンデム重複は第1コピーを表示します。接合 JSON は `left, right, donor, acceptor, REF, ALT` を持つレコードの配列で、座標は1-based のエクソン側の端、未取得のアレル値は `null` です。

従来のカタログでは追加コピー内の RNA-seq 被覆を `observed-rna.npz` から復元します。整列済みの `tracks.npz` に残っていない追加コピー内の donor・acceptor・部位使用率は欠測です。
