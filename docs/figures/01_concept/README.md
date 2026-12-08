# 図1　供給粒子から得られる反応と物性

[掲載用PDF](01_concept.pdf) · [編集用SVG](01_concept.svg) · [600 dpi PNG](01_concept.png) · [全図の一覧](../README.md)

![原子状水素と電子から得る反応セットと電離断面積、分子状水素の解離式から得る標準反応エンタルピー](01_concept.svg)

上段はHと電子を供給した探索です。H⁺を生む電離と、三つの粒子対の弾性散乱が得られました。曲がった矢印は弾性衝突で参加状態が保たれることを示します。右の3点は電離枝に結び付いた引渡し表から抜粋しました。下段は別の入力でH₂の解離式を明示した例です。水平線は反応物を基準にした標準エンタルピーを表し、500 K、標準圧1 barでH₂を1 mol解離する差は+438.5 kJです。装置内の反応頻度や濃度を求める段階は利用側のモデルが担います。

> **Figure 1. From feed particles to model inputs.** (a) A bounded search starting from ground-state H and electrons yields one ionization channel and three elastic channels. Three entries from the ionization cross-section table are shown. (b) A separate input specifies net H₂ dissociation. The standard enthalpy difference at 500 K and 1 bar is given per mole of H₂ dissociated. Cross sections are from Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0, converted from square centimetres to square metres. The enthalpy uses NASA TM-4513 species functions.

イオン化断面積はJanev・Smith（1993）に基づくIAEAの表から取り、cm²をm²に換算しました。[CollisionDB D108105](https://db-amdis.org/collisiondb/datasets/108105/)・[配布条件 CC BY 4.0](https://db-amdis.org/collisiondb/licence/)

[原子状水素の設定](../../../cases/h_mixed/config.yaml) · [分子状水素の設定](../../../cases/h2_thermochemistry/config.yaml) · [NASA TM-4513](https://ntrs.nasa.gov/citations/19940013151) · [作図コード](../source/concept_workflow.py)
