# 図9　水素の5反応に対する判定結果

[掲載用PDF](09_assessment_results.pdf) · [編集用SVG](09_assessment_results.svg) · [600 dpi PNG](09_assessment_results.png) · [全図の一覧](../README.md)

![水素2ケースの全5反応について、命題ごとの成立、未確定、適用外、未評価を比較した図](09_assessment_results.svg)

列は反応、行は判定する問いです。各行を順に通過させる方式ではなく、同じ枝について得られた結論を横断して読めます。例えば電子とHの電離では、断面積を利用できても40 eVでのエネルギー必要条件は未確定です。H₂解離では標準反応量を得られても、総括式には入射対が指定されておらず、固有エネルギー収支は未確定です。40 eVは電子への設定で、重粒子の弾性枝は内部状態が保存されるため相対運動エネルギーがゼロでも必要条件を満たします。

> **Figure 9. Assessment outcomes for five hydrogen channels.** Columns show every candidate in the H + electron and H₂ cases. Rows group propositions by physical meaning. The electron-impact ionization cross section is available (IAEA CollisionDB D108105), while the necessary energy condition at 40 eV remains unresolved. The 40 eV input applies only to electrons. For H₂ dissociation, standard enthalpy and Gibbs energy are available at 500 K and 1 bar, while the net equation leaves the collision partners unspecified.

Hの入力では断面積と速度係数の任意段を追加し、H₂は配布例の設定を使いました。

[Hの入力](../../../cases/h_mixed/config.yaml) · [H₂の入力](../../../cases/h2_thermochemistry/config.yaml) · [IAEA CollisionDB D108105](https://db-amdis.org/collisiondb/datasets/108105/) · [作図コード](../source/assessment_results.py)
