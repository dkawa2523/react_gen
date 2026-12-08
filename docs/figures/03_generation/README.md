# 図3　状態と反応式の生成

[掲載用PDF](03_generation.pdf) · [編集用SVG](03_generation.svg) · [600 dpi PNG](03_generation.png) · [全図の一覧](../README.md)

![イオン準位への割当て、O₂の分割と電子数、同位体交換の結合編集、到達した状態を用いた展開](03_generation.svg)

Arでは、核を保って電荷を変え、指定資料にある二つのAr⁺準位を別候補にします。O₂では、同じOとOの分割でも、断片に割り付けた電荷によって放出する電子数が変わります。¹HとD₂の例では、等価な二つのDのどちらと結合を作っても同じ有向チャネルになります。反応式は1件で、原子対応は2通り残ります。資料で特定できない生成物の内部状態は未指定として保持します。

図3dでは未処理の衝突対を浅い深さから取り出し、指定した規則で状態と式を提案します。既出のチャネルなら根拠や原子対応をまとめ、新しい枝なら登録します。新たに到達した状態のうち展開対象になるものを既存の粒子と組み合わせ、未処理の対に戻します。深さは供給から要した反応段数です。指定したArの3過程では深さ3までに調べる対が尽き、同位体交換では深さ1の上限で未展開の対が残りました。候補の生成だけから、その枝が実際に進む確率は決まりません。

> **Figure 3. Generation of states and directed reaction equations.** (a) Ionization preserves the Ar nucleus and admits distinct ionic levels from the supplied records. (b) Fragment charges determine the outgoing electron count for the same oxygen partition. (c) Editing either equivalent D site gives one directed exchange channel with two atom maps. Product internal states are unassigned. (d) Pairs are expanded in order of depth. Equivalent channels are merged and new eligible states supply further pairs. The bounded Ar search reaches closure, whereas exchange leaves pending pairs at its depth limit.

化学式とネットワークの参加者を対応させる表現にはPathfinderの図2、結合編集の前後で原子の対応を保つ表現にはZhao・Savoieの図を参照しました。[Pathfinder 図2](https://arxiv.org/pdf/2209.04039#page=7)・[Zhao・Savoie Extended Data Fig. 1](https://www.nature.com/articles/s43588-021-00101-3/figures/7)

[生成規則と探索](../../../src/reactgen/generate.py) · [分子グラフの編集](../../../src/reactgen/structure.py) · [作図コード](../source/generation.py)
