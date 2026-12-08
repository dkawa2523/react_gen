# 図7　科学記録と出力ファイル

[掲載用PDF](07_record_flow.pdf) · [編集用SVG](07_record_flow.svg) · [600 dpi PNG](07_record_flow.png) · [全図の一覧](../README.md)

![正規結果を中央に置き、左から入る設定・資料・計算記録と、下に分岐する確認用CSVおよびモデル用ファイルを表示。](07_record_flow.svg)

中央にあるのは実際の `candidates/result.yaml` です。その中の状態・反応候補、量の値と条件、納品判断を、下段の確認用CSVと受領者用パッケージに結びました。例えば、段ごとの判定は `candidates/judgments/`、反応を採用した理由は `selection.csv`、採用式だけを読むときは `delivered/reactions.csv` を開きます。

> **Figure 7. From scientific records to inspection and export.** The saved result binds state and reaction candidates to their assessments, requested quantities and delivery decisions. The lower branches show two uses of that result. Assessment and selection tables support inspection. Export supplies the selected channels, properties and referenced tables to a model.

実行した処理と入出力レコードを区別する配置は、AiiDA 1.0の図2b–cを参考にしました。[AiiDA 1.0 図2](https://arxiv.org/pdf/2003.12476#page=5)

[作図コード](../source/record_flow.py)
