# 反応セット基盤を説明する三つの図案

基盤全体を初めて紹介するときは **A**、解析結果の受け渡しを説明するときは **B**、実際に何を得られるかを示すときは **C** が対応します。図中の文字は英語です。下記で各図を見比べられます。[3案を続けて見る（英文図注付きPDF）](workflow_layouts.pdf)

## A　基盤の境界と処理順

![入力設定・手元の資料から基盤へ入り、全候補の保存結果からモデル用の反応セットを書き出す。下段は粒子から納品反応に至る途中のデータ。](../scheme2_workflow.svg)

上段は「何を入れ、何が返るか」を示します。折り返しのある記号はファイル、中央の長方形は処理を表します。実線が通常の受け渡し、破線は必要な科学量に対して設定した照会・計算です。下段は中央の処理を展開し、各矢印の下に対応する設定名を置きました。全候補に判定が付いた後、納品条件を適用し、選んだ集合内で全反応物が供給から到達できることを確かめます。

> **Layout A. System boundary and reaction-set assembly.** The run combines a study definition with the specified local evidence. Configured lookups or calculations can return records for reassessment. The saved analysis retains every candidate. Export writes the selected reactions and requested properties into a separate package. Panel b traces the data passed between generation, assessment and selection.

[単体PDF](../scheme2_workflow.pdf) · [編集用SVG](../scheme2_workflow.svg) · [600 dpi PNG](../scheme2_workflow.png)

## B　科学記録と出力ファイルの対応

![正規結果を中央に置き、左から入る設定・資料・計算記録と、下に分岐する確認用CSVおよびモデル用ファイルを表示。](record_flow.svg)

中央にあるのは実際の `candidates/result.yaml` です。その中の状態・反応候補、量の値と条件、納品判断を、下段の確認用CSVと受領者用パッケージに結びました。例えば、段ごとの判定は `candidates/judgments/`、反応を採用した理由は `selection.csv`、採用式だけを読むときは `delivered/reactions.csv` を開きます。

> **Layout B. From scientific records to inspection and export.** The saved result binds state and reaction candidates to their assessments, requested quantities and delivery decisions. The lower branches show two uses of that result. Assessment and selection tables support inspection. Export supplies the selected channels, properties and referenced tables to a model.

[単体PDF](record_flow.pdf) · [編集用SVG](record_flow.svg) · [600 dpi PNG](record_flow.png)

## C　水素の供給から断面積の引渡しまで

![上段には水素と電子の供給から生成した全4反応と3命題の判定結果。下段は電離枝に対応する断面積を電子エネルギーに対して描いた図。](hydrogen_trace.svg)

上段には `cases/h_mixed/config.yaml` の**全4候補**と、各候補について**三つの判定項目**を表示しました。電離枝は元素・電荷の保存と反応資料による支持が成立し、固有エネルギーの判定は未確定です。この設定で4枝が選ばれ、断面積を要求した電子電離枝には数表が付きます。下段はその数表の適用域内を描いています。横軸は電子エネルギー（eV、対数目盛）、縦軸は電離断面積（10⁻²¹ m²）です。[実行した入力](../../../../cases/h_mixed/config.yaml)・[断面積の原資料と配布条件](https://db-amdis.org/collisiondb/datasets/108105/)

> **Layout C. From hydrogen feed particles to an exported ionization cross section.** The upper panel shows all four candidates from the specified search and three assessment results per candidate. All four channels are selected. The highlighted ionization reaction alone carries the requested cross-section table. The lower panel plots its tabulated fit within the declared domain, converted to square metres. Source: Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0.

[単体PDF](hydrogen_trace.pdf) · [編集用SVG](hydrogen_trace.svg) · [600 dpi PNG](hydrogen_trace.png)

## 参考にした論文図と設計上の選択

| 案 | 原著の図から取り入れた構成 | 本図への適用 |
|---|---|---|
| A | RePlaChemの図1は、プラズマ化学機構の処理プログラムと入出力ファイルに別の形を与えています。KreitzらのRMGの図1は、反応条件から生成モデルまでの主線に、資料・推算法を側方から接続しています。[RePlaChem 図1](https://arxiv.org/pdf/2507.04401#page=6)・[RMGによる機構生成 図1](https://publikationen.bibliothek.kit.edu/1000161994/151301085#page=3) | 保存と引渡しを続く二つの操作として配置し、任意の取得・計算だけを短い往復矢印で結びました。 |
| B | AiiDAの図2b–cは、入力データ、計算、中間データを分け、同じ計算を異なる粒度でたどれるようにしています。[AiiDA 1.0 図2](https://arxiv.org/pdf/2003.12476#page=5) | 科学記録を中央に置き、同じ記録を査読者が判定表で調べる経路と、モデル利用者に渡す経路を下段で分けました。 |
| C | Pathfinderの図2は、反応ネットワーク内の一つの反応を取り出して、参加者とその反応に付随する量を対応させています。[Pathfinder 図2](https://arxiv.org/pdf/2209.04039#page=7) | 全候補を残したまま一つの電離式を強調し、同じ式を引渡し先の断面積の横に示しました。 |

## 再生成

開発ツリーのルートで以下を実行します。AとBは模式図で、Cは公開CLIの `run` と `export` を一時ディレクトリで実行して描きます。個別図はMatplotlib、合冊はReportLabとpypdfを使います。

```powershell
python docs/figures/schemes/source/overview.py --figure workflow
python docs/figures/schemes/alternatives/source/record_flow.py
python docs/figures/schemes/alternatives/source/hydrogen_trace.py
python docs/figures/methods/source/assemble.py --workflows
```
