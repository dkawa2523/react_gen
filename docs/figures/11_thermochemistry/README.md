# 図11　H₂解離の標準反応熱力学量

[掲載用PDF](11_thermochemistry.pdf) · [編集用SVG](11_thermochemistry.svg) · [600 dpi PNG](11_thermochemistry.png) · [比較に用いた数表（CSV）](11_thermochemistry.csv) · [全図の一覧](../README.md)

![500から4000 Kまでの水素解離の標準反応エンタルピー・ギブズエネルギーと、同じ温度・標準圧でのJANAF表との差](11_thermochemistry.svg)

同じH₂(g) → 2 H(g)について、500–4000 Kの8点でΔᵣH°とΔᵣG°を一組として引き渡しました。各点で状態・量論・温度・標準圧・参照基準・採用モデルがそろっていることを基盤が確認しています。4000 KでΔᵣH°は +463.07 kJ mol⁻¹、ΔᵣG°は −31.01 kJ mol⁻¹となり、同じ反応でも二つの量の符号が異なります。右図はJANAFのH(g)の標準生成量を反応式に合わせて2倍し、引渡し値との差を示したものです。この比較が検証するのは指定8点での標準反応量です。反応速度や装置内の解離率を求めるには別のモデルが必要です。

> **Figure 11. Standard reaction functions for H₂(g) → 2 H(g).** (a) Paired standard reaction enthalpy and Gibbs energy exported at eight temperatures and a standard pressure of 1 bar, using seven-coefficient functions from NASA TM-4513 for both species. (b) Exported values minus twice the corresponding atomic hydrogen formation values in NIST-JANAF table H-001, in kJ per mole of H₂ dissociated. Lines connect evaluated points as guides to the eye.

各温度で同じH₂解離式と標準圧を指定し、納品された標準反応エンタルピーと標準反応ギブズエネルギーの組を用いました。

[NASA TM-4513](https://ntrs.nasa.gov/citations/19940013151) · [使用した係数の来歴](../../../registry/sources/nasa_thermochemistry_2026.yaml) · [NIST-JANAF H-001](https://janaf.nist.gov/tables/H-001.html) · [作図コード](../source/thermochemistry.py)
