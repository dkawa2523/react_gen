# 図10　Arの反応経路と電離エネルギー

[掲載用PDF](10_argon_channels.pdf) · [編集用SVG](10_argon_channels.svg) · [600 dpi PNG](10_argon_channels.png) · [全図の一覧](../README.md)

![探索深さ別のArの全8チャネルと、基底状態間の第一電離エネルギーの資料値・計算値](10_argon_channels.svg)

電子衝撃電離・イオン弾性散乱・中性弾性散乱を選んだ例です。深さ1で電離により生じた2種類のAr⁺が、深さ2では新たな衝突相手になります。各枠は反応の片側に含まれる粒子を個数ごとに示し、自己ループは衝突の前後で参加粒子の内部状態と個数が同じ弾性枝を表します。設定した深さ3までに得た全8枝を表示し、この例では8枝とも納品されました。下段の計算は基底状態間の第一電離に対するものです。上段の微細構造分裂の値をこの計算から与えてはいません。

> **Figure 10. Argon reaction channels and first ionization energy.** (a) All eight channels in a search restricted to electron-impact ionization and ion or neutral elastic scattering. Boxes contain the full particle counts on each side. Loops denote elastic scattering. Depth is the first enumeration step. No additional channel appeared at depth 3. (b) The selected NIST ASD 5.12 ground-state reference is compared with a separate Psi4 1.10.2 Hartree–Fock endpoint calculation using aug-cc-pVDZ.

下段の計算環境はPsi4 1.10.2、1スレッド、メモリ1 GiBです。

[Arの入力](../../../cases/ar/assessment_flow.yaml) · [NIST ASDの電離エネルギーと文献](https://physics.nist.gov/cgi-bin/ASD/ie.pl?biblio=on&e_out=0&format=0&shells_out=on&sp_name_out=on&spectra=Ar&unc_out=on&units=1) · [Ar IIの準位](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable6.htm) · [作図コード](../source/argon_channels.py)
