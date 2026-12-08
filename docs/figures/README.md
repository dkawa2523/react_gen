# 図版

基盤の全体像、候補生成と各判定の手順、出力の読み方と実行例を番号付きの図で示します。**初めて読む場合は[図0　全体像](00_overview/README.md)**から始めてください。各図は下表の「説明している文書」の該当箇所にも載せています。

各図のフォルダーには、解説ページ（README.md）、文字を編集できるSVG、ベクターPDF、600 dpiのPNGが入っています。図の文字は英語で、解説ページに日本語の説明と英文の図注を置いています。図0は幅196 mm、図1〜11は掲載幅175 mmです。

## 基盤の全体像

| 図 | 内容・解説 | 読み取れること | 説明している文書 | 図版 |
|---|---|---|---|---|
| 0 | [plasma-reactgen の全体像](00_overview/README.md) | 判定レイヤーごとの責務、各レイヤーが読む資料・外部DBと補える計算、選定から引渡しまで | [README](../../README.md)・[判定レイヤー別の入力](../input_reference.md#判定レイヤー別の入力)・[用途別の取得元](../data_sources.md#用途別の取得元と参照) | [PDF](00_overview/00_overview.pdf) · [PPTX](00_overview/00_overview.pptx) |
| 1 | [供給粒子から得られる反応と物性](01_concept/README.md) | プラズマ・熱流体モデルへ渡す量の例 | ― | [PDF](01_concept/01_concept.pdf) |
| 2 | [反応セット基盤の全体ワークフロー](02_system_workflow/README.md) | 設定から候補生成、判定、モデルへの引渡しまでの処理の境界 | [現行設計](../core_design.md#依存方向) | [PDF](02_system_workflow/02_system_workflow.pdf) |

## 生成と判定の手順

| 図 | 内容・解説 | 読み取れること | 説明している文書 | 図版 |
|---|---|---|---|---|
| 3 | [状態と反応式の生成](03_generation/README.md) | 準位・量論・構造編集と探索の打切り | [現行設計](../core_design.md#入力候補証拠)・[結合編集](../reaction_judgment_matrix.md#イオン中性に共通する結合編集) | [PDF](03_generation/03_generation.pdf) |
| 4 | [状態整合・保存則・式整合](04_state_balance/README.md) | 状態の同定と存在支持、元素・電荷収支、過程の検査 | [共通の判定](../reaction_judgment_matrix.md#保存則状態対応端点差と衝突条件) | [PDF](04_state_balance/04_state_balance.pdf) |
| 5 | [熱力学・固有エネルギー・入射条件](05_energy/README.md) | 標準反応量、反応自身の許容域、指定エネルギーでの比較 | [共通の判定](../reaction_judgment_matrix.md#保存則状態対応端点差と衝突条件) | [PDF](05_energy/05_energy.pdf) |
| 6 | [反応資料・断面積・速度係数](06_reaction_data/README.md) | チャネルの支持と数値データの利用可否 | [共通の判定](../reaction_judgment_matrix.md#保存則状態対応端点差と衝突条件) | [PDF](06_reaction_data/06_reaction_data.pdf) |

## 出力の読み方と実行例

| 図 | 内容・解説 | 読み取れること | 説明している文書 | 図版 |
|---|---|---|---|---|
| 7 | [科学記録と出力ファイル](07_record_flow/README.md) | 全候補の正規結果から判定表・採否表・納品物への対応 | [README](../../README.md#結果と経路)・[出力仕様](../output_reference.md) | [PDF](07_record_flow/07_record_flow.pdf) |
| 8 | [水素の供給から電離断面積の引渡しまで](08_hydrogen_trace/README.md) | 全4候補の判定と1本の電離枝に付く数表 | [README](../../README.md#目的に合う設定例) | [PDF](08_hydrogen_trace/08_hydrogen_trace.pdf) |
| 9 | [水素の5反応に対する判定結果](09_assessment_results/README.md) | 原子状水素と分子状水素を例に命題ごとの結論を比較 | [判定と数値利用](../output_reference.md#判定と数値利用) | [PDF](09_assessment_results/09_assessment_results.pdf) |
| 10 | [Arの反応経路と電離エネルギー](10_argon_channels/README.md) | 指定した探索範囲の全8枝とNIST・Psi4の比較 | [README](../../README.md#目的に合う設定例) | [PDF](10_argon_channels/10_argon_channels.pdf) |
| 11 | [H₂解離の標準反応熱力学量](11_thermochemistry/README.md) | 8温度点の標準反応エンタルピー・ギブズエネルギーとJANAFとの差 | [README](../../README.md#目的に合う設定例) | [PDF](11_thermochemistry/11_thermochemistry.pdf) |

図11には温度ごとの[比較数表](11_thermochemistry/11_thermochemistry.csv)も添えています。各自の解析結果から反応経路・判定別のグラフやHTMLを出力する手順は、[出力仕様](../output_reference.md#単体図とオフラインhtml)にあります。

ソース配布物には、そこに含まれる文書が載せる図0・3〜7・9のSVGだけを収録します。NISTやJANAFの値を描いた図10・11と、事例を示す図1・2・8は開発ツリーの文書だけに載せています。

## 図を作り直す

作図スクリプトは [source/](source) にあります。リポジトリのルートで `python docs/figures/source/<スクリプト>` を実行すると、対応する番号付きフォルダーの図版を上書きします。別の場所に出力する場合は `--out DIR` を指定します。出力には日時を書き込まないので、入力と環境が同じなら同一のファイルになります。

| スクリプト | 図 | 実行に必要なもの |
|---|---|---|
| [overview.py](source/overview.py)・[overview_pptx.py](source/overview_pptx.py) | 0 | Matplotlib。PowerPoint版はpython-pptxとPillow。内容は [overview_content.py](source/overview_content.py) を共有 |
| [concept_workflow.py](source/concept_workflow.py) | 1・2 | Matplotlib。図1は水素の2例を実行する |
| [generation.py](source/generation.py) | 3 | Matplotlibと構造照合の任意依存（`.[structure]`） |
| [state_energy.py](source/state_energy.py) | 4・5 | Matplotlib |
| [reaction_data.py](source/reaction_data.py) | 6 | Matplotlibと開発ツリーのRegistry |
| [record_flow.py](source/record_flow.py) | 7 | Matplotlib |
| [hydrogen_trace.py](source/hydrogen_trace.py) | 8 | Matplotlib。水素の例を実行して書き出す |
| [assessment_results.py](source/assessment_results.py) | 9 | Matplotlib。水素の2例を実行する |
| [argon_channels.py](source/argon_channels.py) | 10 | 完了した [Arの全判定例](../../cases/ar/assessment_flow.yaml) の実行ディレクトリ（NIST ASD照会とPsi4計算を含む）とNode.js |
| [thermochemistry.py](source/thermochemistry.py) | 11 | Matplotlib。H₂解離を8温度点で実行する |
| [assemble.py](source/assemble.py) | 全図または指定した図 | pypdfとreportlab。各図のPDFと英文図注を1冊にまとめ、`--out` のPDFに書き出す |
