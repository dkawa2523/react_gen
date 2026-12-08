# 図8　水素の供給から電離断面積の引渡しまで

[掲載用PDF](08_hydrogen_trace.pdf) · [編集用SVG](08_hydrogen_trace.svg) · [600 dpi PNG](08_hydrogen_trace.png) · [全図の一覧](../README.md)

![上段には水素と電子の供給から生成した全4反応と3命題の判定結果。下段は電離枝に対応する断面積を電子エネルギーに対して描いた図。](08_hydrogen_trace.svg)

上段には `cases/h_mixed/config.yaml` の**全4候補**と、各候補について**三つの判定項目**を表示しました。電離枝は元素・電荷の保存と反応資料による支持が成立し、固有エネルギーの判定は未確定です。この設定で4枝が選ばれ、断面積を要求した電子電離枝には数表が付きます。下段はその数表の適用域内を描いています。横軸は電子エネルギー（eV、対数目盛）、縦軸は電離断面積（10⁻²¹ m²）です。[実行した入力](../../../cases/h_mixed/config.yaml)・[断面積の原資料と配布条件](https://db-amdis.org/collisiondb/datasets/108105/)

> **Figure 8. From hydrogen feed particles to an exported ionization cross section.** The upper panel shows all four candidates from the specified search and three assessment results per candidate. All four channels are selected. The highlighted ionization reaction alone carries the requested cross-section table. The lower panel plots its tabulated fit within the declared domain, converted to square metres. Source: Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0.

ネットワークに含まれる一つの反応とその反応に付随する量を対応させる表現は、Pathfinderの図2を参考にしました。[Pathfinder 図2](https://arxiv.org/pdf/2209.04039#page=7)・[断面積の配布条件 CC BY 4.0](https://db-amdis.org/collisiondb/licence/)

[作図コード](../source/hydrogen_trace.py)
