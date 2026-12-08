# 図2　反応セット基盤の全体ワークフロー

[掲載用PDF](02_system_workflow.pdf) · [編集用SVG](02_system_workflow.svg) · [600 dpi PNG](02_system_workflow.png) · [全図の一覧](../README.md)

![上段に設定・初期資料から基盤、全候補の保存結果、モデルへの引渡しを配置。下段は供給状態、候補、判定済みの枝、選定集合の順に示す。](02_system_workflow.svg)

上段は利用者と基盤の間で受け渡すファイルを示します。下段は中央の処理を展開し、設定により、供給粒子がどのように候補式、判定をもつ反応、納品集合へ進むかを左から右に示します。出力ファイルの対応は[科学記録と出力ファイル](../07_record_flow/README.md)、一つの枝を引渡しまでたどる例は[水素の反応セット](../08_hydrogen_trace/README.md)を参照してください。

| 工程 | 利用者が与えるもの | 次に渡るもの |
|---|---|---|
| 候補生成 | `case` の供給・必要に応じた明示式、`exploration` の過程と上限。`data.initial` に利用するローカルRegistryやsnapshotを指定する。 | 参加状態、反応の向き、粒子の役割、量論を持つ候補式 |
| 全候補の評価 | 保存則と式整合は常時検査する。`assessments` で状態・熱力学・エネルギー等の実行順と方法を選び、必要な参照点や衝突条件を与える。 | 各候補の命題別の結論、量・条件・根拠、不足した情報 |
| 資料取得・計算（破線） | 判定や納品が要求する対象・量に対して、`data.operations` や段内の計算方法を指定する。例は原子準位のNIST ASD照会、分子構造のPubChem照会、端点エネルギーの計算。 | 新しい科学記録や計算結果を同じ解析へ渡して再評価する。資料と計算をともに指定した場合は、資料値を得た場合も計算を試みる。 |
| 反応の選定 | `delivery` の採否条件、要求する物性、状態の分解能を適用する。 | 各候補の採否と理由、選択集合の中で供給から到達できた反応 |

`rgen run` の出力先には、全候補の科学記録をもつ `candidates/result.yaml`、判定別の表 `candidates/judgments/`、採否と理由を記録する `selection.csv`、採用式を載せる `delivered/reactions.csv` があります。`run.yaml` は試みた操作と成果物の実行記録です。`rgen export` で別ディレクトリに書き出す `delivery.yaml` は、反応と要求量を受け取るモデル側の入口です。必要な数表も一緒に渡せます。

図の主線は反応セットを作る利用経路です。特定の状態量だけを要求するときは供給や反応経路を必要とせず、同じ引渡し形式で受け取れます。保存後にローカルの断面積・速度係数を追加照合する操作は `rgen ingest` にあります。[設定の全体像](../../input_reference.md)・[出力仕様](../../output_reference.md)

> **Figure 2. System boundary and reaction-set assembly.** (a) A run uses a study definition and the specified local evidence. Configured retrieval or calculation returns scientific records for reassessment. All candidates are retained in the saved analysis. A separate export supplies selected reactions and requested quantities to plasma or thermal-fluid models. (b) Search limits define the candidate equations. Assessments attach verdicts to every candidate. Delivery criteria and reachability of every reactant within the selected set determine which reactions are delivered.

ファイルと処理を区別する表現はRePlaChemの図1、主たる処理に情報源を接続する表現はKreitzらのRMGの図1を参考にしました。[RePlaChem 図1](https://arxiv.org/pdf/2507.04401#page=6)・[RMG 図1](https://publikationen.bibliothek.kit.edu/1000161994/151301085#page=3)

[入力例](../../../cases/h_mixed/config.yaml) · [解析](../../../src/reactgen/pipeline.py) · [補完と再評価](../../../src/reactgen_workflow/runner.py) · [採否と到達性](../../../src/reactgen_workflow/work.py) · [作図コード](../source/concept_workflow.py)
