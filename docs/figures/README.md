# 論文・基盤説明用の図版

**基盤を初めて説明する場合は[図2　全体ワークフロー](02_system_workflow/README.md)**、出力データの使い方を示す場合は[図7　科学記録と出力ファイル](07_record_flow/README.md)、一つの反応を入力から納品までたどる場合は[図8　水素の実行例](08_hydrogen_trace/README.md)を使えます。

各行の図名から、プレビュー、日英の図注、入力条件と出典を開けます。各図のフォルダーには掲載幅175 mmのベクターPDF、文字を編集できるSVG、600 dpiのPNGが入っています。

## 基盤の目的と判定方法

| 図 | 内容・図注 | 読み取れること | 図版 |
|---|---|---|---|
| 1 | [供給粒子から得られる反応と物性](01_concept/README.md) | プラズマ・熱流体モデルへ渡す量の例 | [PDF](01_concept/01_concept.pdf) |
| 2 | [反応セット基盤の全体ワークフロー](02_system_workflow/README.md) | 設定から候補生成、判定、モデルへの引渡しまで | [PDF](02_system_workflow/02_system_workflow.pdf) |
| 3 | [状態と反応式の生成](03_generation/README.md) | 準位・量論・構造編集と探索の打切り | [PDF](03_generation/03_generation.pdf) |
| 4 | [状態整合・保存則・式整合](04_state_balance/README.md) | 状態の同定と存在支持、元素・電荷収支、過程の検査 | [PDF](04_state_balance/04_state_balance.pdf) |
| 5 | [熱力学・固有エネルギー・入射条件](05_energy/README.md) | 標準反応量、反応自身の許容域、指定エネルギーでの比較 | [PDF](05_energy/05_energy.pdf) |
| 6 | [反応資料・断面積・速度係数](06_reaction_data/README.md) | チャネルの支持と数値データの利用可否 | [PDF](06_reaction_data/06_reaction_data.pdf) |

## 出力の読み方と実行例

| 図 | 内容・図注 | 読み取れること | 図版 |
|---|---|---|---|
| 7 | [科学記録と出力ファイル](07_record_flow/README.md) | 全候補の正規結果から判定表・採否表・納品物への対応 | [PDF](07_record_flow/07_record_flow.pdf) |
| 8 | [水素の供給から電離断面積の引渡しまで](08_hydrogen_trace/README.md) | 全4候補の判定と1本の電離枝に付く数表 | [PDF](08_hydrogen_trace/08_hydrogen_trace.pdf) |
| 9 | [水素の5反応に対する判定結果](09_assessment_results/README.md) | 原子状水素と分子状水素を例に命題ごとの結論を比較 | [PDF](09_assessment_results/09_assessment_results.pdf) |
| 10 | [Arの反応経路と電離エネルギー](10_argon_channels/README.md) | 指定した探索範囲の全8枝とNIST・Psi4の比較 | [PDF](10_argon_channels/10_argon_channels.pdf) |
| 11 | [H₂解離の標準反応熱力学量](11_thermochemistry/README.md) | 8温度点の標準反応エンタルピー・ギブズエネルギーとJANAFとの差 | [PDF](11_thermochemistry/11_thermochemistry.pdf) |

図11には温度ごとの[比較数表](11_thermochemistry/11_thermochemistry.csv)も添えています。各自の解析結果から反応経路・判定別のグラフやHTMLを出力する手順は、[出力仕様](../output_reference.md#単体図とオフラインhtml)にあります。
