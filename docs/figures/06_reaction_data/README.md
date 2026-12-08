# 図6　反応資料・断面積・速度係数

[掲載用PDF](06_reaction_data.pdf) · [編集用SVG](06_reaction_data.svg) · [600 dpi PNG](06_reaction_data.png) · [全図の一覧](../README.md)

![水素の電子衝撃電離について、チャネルの裏付けと断面積の利用可否、速度係数の直接資料と変換の違いを調べる分岐](06_reaction_data.svg)

同じe⁻ + H(1s) → H⁺ + 2 e⁻を三つの問いで調べます。図6aは状態・量論・過程が一致する審査済みの宣言を照合します。図6bは局所資料の断面積について対象と測定量、単位、適用域を確認し、有効域内の表値を描いています。図6cの速度係数には独自の反応次数・単位・条件があります。この例では断面積は引き渡せますが、速度係数は未確定です。図中の積分は、規格化した電子エネルギー分布を用いて別途必要になる平均化を表します。この段は積分を自動実行しません。

> **Figure 6. Three uses of local evidence for ionization of H(1s).** (a) A reviewed assertion supports the state-resolved channel. (b) The qualified cross-section table supplies values in its declared domain. (c) A direct rate coefficient is tested for order, units and conditions. With only a cross section, averaging additionally requires a normalized electron-energy distribution and a separate calculation. Solid branches show the example and dashed branches show alternatives. Tabulated fit values are from Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0, converted from square centimetres to square metres.

電離反応と断面積曲線の配置にはJanev・Smithの水素電離図を参照しました。[原著 §1.2.1](https://www-pub.iaea.org/MTCD/Publications/PDF/Pub23vol4_web.pdf#page=41)

[数値判定](../../../src/reactgen/numeric.py) · [断面積の取得・変更記録](../../../registry/sources/collisiondb_2026.yaml) · [D108105](https://db-amdis.org/collisiondb/datasets/108105/) · [IAEAのライセンス](https://db-amdis.org/collisiondb/licence/) · [作図コード](../source/reaction_data.py)
