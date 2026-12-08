# 図5　熱力学・固有エネルギー・入射条件

[掲載用PDF](05_energy.pdf) · [編集用SVG](05_energy.svg) · [600 dpi PNG](05_energy.png) · [全図の一覧](../README.md)

![指定温度の熱化学量を採用する手順と、Ar励起の固有エネルギー許容域を指定点で調べる手順](05_energy.svg)

熱力学段は反応の共通参照エンタルピーと、指定温度・標準圧の標準反応量を扱います。図5aのNASA7は資料の熱関数、RRHOは気相の剛体回転子・調和振動子モデルを使う計算経路です。両方を指定した場合は方法別の結果を保持し、各量の採用規則に従います。ΔᵣH°とΔᵣG°を組として引き渡すには、両方の採用結果の状態・量論・評価点・参照基準・モデルが整合する必要があります。

図5bの二粒子出口では、始終状態の内部エネルギー差から許される相対運動エネルギーの範囲を求めます。この範囲の有無は入射エネルギーを指定せず判定できます。図5cは同じ枝に、重心系の入射点を別々に与えた実行結果です。必要条件は10 eVで不成立、14 eVで成立しました。成立から励起確率や断面積の大きさは決まりません。

> **Figure 5. Three energy-related questions.** (a) Standard reaction quantities for H₂ dissociation use a common temperature and standard pressure. Reference and calculation routes have separate outcomes. Paired delivery additionally checks the basis of the two selected quantities. (b) For electron-impact excitation of Ar(1s₅), a two-particle exit admits centre-of-mass energies at or above the 11.548 eV internal level gap. (c) Two runs give opposite necessary-condition verdicts at 10 and 14 eV for the same intrinsically allowed channel.

Ar励起の照合ではArと電子を供給し、電子励起に限定して探索深さ1、`max_atoms: 1`、初期資料 `registry` を使いました。図5cでは `collision.single` の入射粒子を電子、標的をArとし、重心系のエネルギーを10 eVまたは14 eVに指定しています。[入力仕様](../../input_reference.md)・[Arの準位図と表記](https://mrzgroup.engr.ucr.edu/sites/default/files/2019-02/1995_JAP_mcmillin.pdf#page=2)

[熱化学モデルの受入](../../computation_design.md) · [組の整合](../../../src/reactgen/thermal_pair.py) · [衝突条件と判定](../../../src/reactgen/screening.py) · [作図コード](../source/state_energy.py)
