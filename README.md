# ag2-variant-viewer

[ag2-variant-scorer](https://github.com/atollray/ag2-variant-scorer) のヒト GRCh38 run から候補を選び、AlphaGenome 2 の詳細予測を取得・閲覧するローカル用 Streamlit アプリです。

- **Get prediction** — run の変異・採点条件・予測窓を引き継ぎ、未取得の予測を API から取得します。
- **RNA_SEQ gene** — 遺伝子別スコア順位表、閾値を超えた遺伝子と変異の位置図、選択した遺伝子の RNA-seq 被覆とエクソン別集計。順位表のセルをクリックすると位置図が切り替わります。
- **Splicing** — 転写産物、REF・ALT の接合、donor・acceptor 確率、部位使用率、RNA-seq 被覆を共通の横軸で表示します。全体・注目部位・変異周辺を切り替え、図や表を保存できます。
- **Export** — 保存済み予測を選び、PNG と検索できる画像一覧をローカルに書き出します。

## 起動

Python 3.12 の仮想環境で以下を実行します。

```shell
python -m pip install -r requirements.txt
python -m streamlit run app.py --server.address 127.0.0.1
```

## run から詳細予測を取得する

1. API キーを環境変数 `ALPHA_GENOME_API_KEY` またはホームディレクトリの `.config/alphagenome/api_key.txt` に設定します。保存済み予測の閲覧にはキーは不要です。
2. **Get prediction** に scorer の run を指定します。必要なファイルは `request.json`、`variants.tsv`、`requests.tsv`、存在する場合は `rejected.tsv` です。同じ run から生成した `summarize --gene-conditions` または `--review-policy` の summary を追加すると、遺伝子別順位やレビュー候補を表示できます。閾値のない集計では「run の全変異・条件」を選びます。
3. 遺伝子の位置・転写産物・統合図には [GRCh38 GENCODE v46 注釈（Feather）](https://storage.googleapis.com/alphagenome/reference/gencode/hg38/gencode.v46.annotation.gtf.gz.feather) をローカルに保存し、注釈欄で指定します。run、summary、注釈の初期値をそれぞれ `AG2_VIEWER_RUN`、`AG2_VIEWER_SUMMARY`、`AG2_VIEWER_ANNOTATION` で指定できます。
4. 一覧は変異・条件・予測窓ごとに1行です。「レビュー対象」は件数制限内の候補遺伝子、「閾値を超えた全候補」は制限外を含む候補遺伝子、「run の全変異・条件」は採点が完了した全組を表示します。最後の範囲には該当スコアが0件の組も含みます。保存済みの列は4出力のうち保存できた数です。
5. summary がある場合、選択範囲内の遺伝子数、絶対値が最大の符号付き RNA LFC と最大の統合スプライシングスコア、それぞれの遺伝子を表示します。表の左端で複数行を選択し、「該当遺伝子の詳細」を開くと、選択した各組の遺伝子別スコアやレビュー理由を確認できます。行を選択していない場合は表の下のセレクターで1件を指定します。
6. 取得ボタンを押すと選択した対象を順に処理します。既定は RNA_SEQ とスプライシング3出力です。未取得分について変異の位置と配列、モデル、条件、窓を AlphaGenome API に送信します。途中で失敗しても次の対象に進み、再実行時は保存済みの出力を再利用します。
7. 「取得状況・詳細を確認する対象」で1件を選び、**RNA_SEQ gene で開く** または **Splicing で開く** を押します。登録済みの候補は再起動後も共通セレクターに残ります。予測だけを先に取得した場合は後から同じ要求に summary と注釈を指定して再登録できます。

順位・閾値・スプライシング成分は scorer 集計から読みます。統合図では、観測条件に対応する鎖別の donor / acceptor、observed ENCODE total RNA-seq の使用率・接合、paired-end の RNA 被覆を使います。条件・鎖で対応するトラックがない場合は欠測です。個別トラックでは、保存した全トラックをアレルの配列座標で確認できます。

## 転写産物の選択（GENCODE v46）

**Splicing** では「転写産物」を開くと、表示する転写産物を追加・削除できます。表示範囲を変えても選択は維持され、「推奨に戻す」で初期状態に戻ります。画面と PNG には各行の転写産物 ID を表示し、MANE Select に ★ を付けます。行数に応じて図の高さが変わります。

- 初めに MANE Select、なければ Ensembl Canonical を選びます。次に、注目接合と一致するもの、片端を共有して接合相手が異なるもの、SV がエクソンに重なるかイントロンのみに重なるかが異なるものを、既に選んだ転写産物で説明できない場合に追加します。本数は固定しません。
- 注目接合との一致には、同じ転写産物の隣接エクソン間で両端の座標が一致する必要があります。重複では重複元、通常の挿入では挿入点の両側の塩基を使い、エクソン境界も区別します。転写範囲外の SV はイントロン内に含めません。
- 選択は予測弧や遺伝子別スコアに影響しません。注釈との一致だけでは、予測シグナルの由来やその組織での転写産物の発現は特定できません。

**RNA_SEQ gene** のエクソン別集計は、同じ優先順で1本を初期選択します。旧カタログの代表タグは `AG2_VIEWER_ANNOTATION` で指定した注釈からバージョン付き ID で照合します。代表タグがない場合、Splicing は接合や SV との関係を優先し、該当がない場合と RNA_SEQ gene では ID 順の先頭を使います。

## Splicing の Gain / Loss

画面上部の4項目は、選択した遺伝子の鎖に対応する `SPLICE_SITES` の予測確率から計算します。GENCODE v46 の遺伝子範囲と保存範囲の共通部分で、REF と ALT を比較できる塩基だけを使います。Donor と Acceptor ごとに ALT − REF の正の最大値（▲ Gain、青緑）と負の最小値（▼ Loss、紫）、REF → ALT、GRCh38 の座標を表示します。

- 挿入内や欠失内など、対応する塩基がない位置は集計から除きます。該当方向の変化がないときと、比較できる値がないときは区別します。同じ最大変化が複数あれば最も小さい座標を表示します。
- 表示範囲や転写産物を切り替えても、4項目は変わりません。**ALT − REF（既定）** では図の範囲に入った最大変化点を英語のラベルと参照座標で示します。部位使用率も同じ配色で差分を表示します。**REF / ALT** では各トラックの予測値を比較できます。RNA-seq 被覆は両モードとも REF（青破線）と ALT（赤実線）の予測値を表示します。
- **ALT − REF** では、▲▼の遺伝子内最大変化点に加え、同じ遺伝子内で `|ALT − REF| ≥ 0.10` の局所ピークを○で表示します。これは図に印を付ける基準で、上部の4項目や scorer の判定には影響しません。最大変化点にはこの閾値を適用しません。
- ピークは表示範囲の切り出しや間引きの前に、Donor・Acceptor の増減別に 1 bp 値から検出します。欠測区間をまたいで比較せず、同じ高さが続く頂点は最も小さい座標にまとめます。近接していても別の頂点は残します。
- Gain は予測確率の増加であり、新たな接合の成立を保証しません。接合シグナルの変化が最大の接合と、その両端の使用率は「注目接合のシグナル・使用率」を開くと確認できます。

## 接合と挿入の読み方

Splicing の接合は REF・ALT を別の段に上向きに描きます。各アレルのシグナルが 0.5 以上の弧をすべて表示します。弧の高さは `log(1 + シグナル)` に比例し、太さはシグナルに応じて最大 10 px まで増えます。同じ変異・遺伝子・条件の両アレルと3つの表示範囲で共通の尺度を使います。図中の数値は変換前の値です。接合の中心が範囲内にあるときに数値の表示対象とし、0.5 未満の相手側や注目接合の値は基線の下に配置します。

**数値表示**は「表示範囲」を切り替えるたびに再計算します。どの設定でも接合弧の本数・尺度と TSV の内容は変わりません。

- **自動（既定）** — 通常は全数値を表示します。接合1段の高さが170 pxを超える場合は、注目接合を最優先に、REF と ALT の絶対差が大きい順に両方の数値が収まる組を表示します。片側のみ取得済みの接合はその後に、取得値の大きい順で配置します。省略時は表示組数を図にも記載します。部位確率は▲▼を優先し、次に変化幅の大きい○から順に数値と座標を配置します。混み合う場合も○は残します。
- **すべて** — 密集時には高い弧の数値を横位置順に複数段に並べ、必要な高さを確保します。表示範囲内の追加ピークすべてに数値と座標を付けます。
- **なし** — 接合と塩基別トラックの数値ラベルと、部位確率の▲▼・○を非表示にします。上部の4項目とグラフの線は残ります。

配置は保存する PNG の横幅を基準にします。グラフ内のマウス操作による拡大やウィンドウ幅の変更では再配置しません。

Splicing と RNA_SEQ gene の被覆図では、挿入点を含むときに挿入配列をオレンジの帯で展開します。`AG2_VIEWER_FASTA` に索引付き GRCh38 FASTA を指定し、挿入配列が直前の参照配列と一致した場合は、タンデム重複として重複元を水色で示します。変異周辺では元のコピーと挿入されたコピーの両方を表示します。

- 挿入内は ALT 配列上の `INS+1` から始まり、挿入後は元の GRCh38 座標に戻ります。挿入を含む 1 bp TSV では `position_1based` と `insertion_offset_1based` を別の列に保存します。
- 挿入内の REF と差分は欠測です。遺伝子の位置図とエクソン集計は参照座標に基づき、追加コピーを含めません。欠失区間と予測窓を外れた ALT 値は欠測です。
- [AlphaGenome 2 の接合端点](https://google-deepmind-alphagenome.readthedocs-hosted.com/colabs/v2/working_with_indels.html) は参照座標です。挿入点にある ALT 接合端を白丸で示します。挿入内部の正確な接合位置はこの座標から特定できません。
- 従来のカタログでは追加コピー内の RNA-seq 被覆を `observed-rna.npz` から復元します。整列済みの `tracks.npz` に残っていない追加コピー内の donor・acceptor・部位使用率は欠測です。

## 図の表示範囲

Splicing と RNA_SEQ gene の被覆図では、遺伝子全体は遺伝子長の5%（最低90 bp）、変異周辺は変異区間長（挿入・タンデム重複では挿入長）の20%（最低110 bp）を左右それぞれに加えます。Splicing の注目部位周辺は接合両端を含む区間長の20%（最低250 bp）です。余白は1 bp 単位で切り上げ、保存済みデータの範囲に収めます。注目接合は遺伝子の両側90 bpまでに両端がある接合から選びます。

## 画像の一括書き出し

**Export** で保存済みの全件・一覧からの選択・Get prediction の選択行・読み込み中の run から対象を選びます。旧カタログを指定するとそのデータも一覧に加わります。変異名が同じでも条件や窓が違う予測は別々に出力します。未取得の変異を含めても API は呼びません。未登録の対象は Get prediction で取得・登録し、同じ出力先で再実行してください。

Plotly の PNG 化には Playwright とブラウザを使用します。Windows では既存の Edge、Chrome、Playwright の Chromium の順に試します。ほかの OS では Chromium、Chrome の順です。必要なら同じ仮想環境で `python -m playwright install chromium` を初回に実行します。`AG2_VIEWER_BROWSER` を `msedge` または `chrome` にすると指定したブラウザだけを使います。画像化はローカルの Plotly.js とオフラインのブラウザページで行います。

### 画面を開かずに書き出す

リポジトリのルートで実行します。最初の例は登録済みの全件から、遺伝子全体の Splicing 差分を1件につき1枚出力します。

```shell
python -m ag2viewer export --output ./figures
python -m ag2viewer export --output ./review --run ./run --summary ./summary --targets hits --plots splicing rna coverage --regions gene focus variant --modes delta alleles --workers 2
python -m ag2viewer export --output ./prepared --catalog ./catalog.json --case example
```

| オプション | 動作 |
|---|---|
| `--cache-dir` | 登録済み SQLite のあるディレクトリ。未指定なら画面と同じ場所を読み取り専用で開きます。 |
| `--run`、`--summary`、`--targets` | run から全件 `all`、レビュー対象 `review`、閾値通過全件 `hits` を選択。後二者は summary が必要です。図のスコア・注釈は登録済みの情報を使用します。別の summary に変更した場合は先に再登録してください。 |
| `--catalog`、`--case` | CLI で旧カタログだけを処理するには `--catalog` を明示します。`--case` は変異 ID で絞り込み、複数回指定できます。 |
| `--plots` | `splicing` は自動選択した転写産物の統合図、`rna` は閾値通過一覧・位置図、`coverage` は RNA 首位遺伝子の既定転写産物の被覆図です。 |
| `--regions` | `gene` は遺伝子全体、`focus` は注目部位周辺（Splicing のみ）、`variant` は変異周辺。RNA 一覧は1件に1枚です。 |
| `--modes`、`--labels` | Splicing は `delta`（ALT − REF）、`alleles`（REF / ALT）を複数指定できます。数値は `auto`、`all`、`none` から1つ選びます。 |
| `--scale`、`--workers` | Plotly の幅は1200 px × 倍率1〜3（既定2）。RNA 一覧は160 dpi固定。画像化の並列数は1〜4（既定1）。1でも次の図の準備と画像化を並行します。増やすとブラウザのメモリ使用量も増加します。 |

### 出力と再開

空のフォルダか、この機能で作成した出力先を使います。画面を別ホストで起動している場合はそのホスト上に保存されます。長時間の一括出力には CLI が便利です。

- `index.html` で変異・遺伝子・転写産物 ID の検索、図の絞り込み、原寸 PNG の表示ができます。画像と一緒にフォルダごと保管してください。
- `manifest.tsv` に対象、条件、図の設定、転写産物の表示順、処理結果と PNG のハッシュを記録します。閾値通過0件の RNA 一覧は `skipped`、未登録・注釈不足などは `error` です。`errors.tsv` は失敗のみを収録し、ほかの図の処理を続けます。エラーを含むと CLI は終了コード1を返します。
- PNG ごとに完了記録を JSON で保存します。中断後は同じコマンドで再開できます。登録内容、出力データの記録、外部ファイルの場所・サイズ・更新時刻、描画設定と PNG のハッシュを確認し、完成済み画像を再利用します。強制再生成には `--force` を使います。各回の HTML・TSV はその回の対象で更新し、過去の別設定の画像は残ります。
- 出力には変異 ID・座標・遺伝子名が含まれます。リポジトリ外の研究用フォルダに保存し、共有前に内容を確認してください。

## ローカルデータ

取得結果・アレル配列・トラック情報・登録済み候補のスコアはユーザー別の SQLite に保存します。モデル、SDK 版、条件、窓、変異が同一なら別の候補名からも出力単位で再利用します。保存先は Windows では `%LOCALAPPDATA%/ag2-variant-viewer`、それ以外では `$XDG_CACHE_HOME/ag2-variant-viewer` または `~/.cache/ag2-variant-viewer` です。`AG2_VIEWER_CACHE_DIR` で変更できます。注釈ファイルは登録時の場所に保管してください。キー、run、カタログ、キャッシュはリポジトリ外で管理します。

従来の準備済みデータを併用する場合は、`AG2_VIEWER_CATALOG` に次の形式の JSON を指定します。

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
