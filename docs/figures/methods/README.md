# 論文用図版　プラズマ反応セットの生成・判定・引渡し

方法節には、反応セットを得るまでの流れを示す図1と、各判定の意味を実例で示す図2を使えます。結果節には、生成できた経路を論じる場合は図3、熱流体モデルに渡す物性値を論じる場合は図4が対応します。[全4図と英文図注を収めたPDF](methods_figures.pdf)

各図のPDFはベクター原稿、SVGは文字や線を編集できる原稿、PNGは600 dpiの画像です。掲載時の想定幅は約175 mmです。

基盤を紹介する際は、設定項目、処理間で渡すデータ、出力ファイルを一枚で追える[全体ワークフロー図](../schemes/scheme2_workflow.svg)を使えます。状態と反応式を組み立てる手順や各判定の入力・分岐・結論は、別冊の[生成と判定アルゴリズムの図版](../schemes/README.md)にあります。

## 図1　供給粒子から反応セットまで

![供給と探索、全候補の評価、資料補完、採否と到達性、保存と引渡しの処理フロー](fig1_workflow.svg)

供給した状態と探索範囲から候補を生成し、全候補について判定を保存します。破線は、設定した量を取得・計算し、新しい資料が加わったときに状態同定から再評価する経路です。納品段階で必要な判定・量を満たす枝を選び、その集合内で全反応物が供給から到達できるかを調べます。保存後に行う断面積や速度係数の追加照合は別の出口として示しました。ここでは反応セットの生成経路を扱います。

> **Figure 1. Generation and selection of a plasma reaction set.** Feed particles and search bounds determine the candidate channels. Each candidate is assessed. Dashed arrows show configured retrieval or calculation and reassessment when new records are incorporated. Delivery requires the specified verdicts and quantities, and reachability of every reactant within the selected set. Additional numerical data can be matched to the saved candidates in a separate operation.

[PDF](fig1_workflow.pdf) · [SVG](fig1_workflow.svg) · [PNG](fig1_workflow.png) · [Graphviz原稿](source/fig1_workflow.gv) · [処理の責務と実装](../../core_design.md)

## 図2　同じ反応について何が判定できたか

![水素2ケースの全5反応について、命題ごとの成立、未確定、適用外、未評価を比較した図](fig2_assessments.svg)

列は反応、行は判定する問いです。各行を順に通過させる方式ではなく、同じ枝について得られた結論を横断して読めます。例えば電子とHの電離では、断面積を利用できても40 eVでのエネルギー必要条件は未確定です。H₂解離では標準反応量を得られても、総括式には入射対が指定されておらず、固有エネルギー収支は未確定です。40 eVは電子への設定で、重粒子の弾性枝は内部状態が保存されるため相対運動エネルギーがゼロでも必要条件を満たします。

> **Figure 2. Assessment outcomes for five hydrogen channels.** Columns show every candidate in the H + electron and H₂ cases. Rows group propositions by physical meaning. The electron-impact ionization cross section is available (IAEA CollisionDB D108105), while the necessary energy condition at 40 eV remains unresolved. The 40 eV input applies only to electrons. For H₂ dissociation, standard enthalpy and Gibbs energy are available at 500 K and 1 bar, while the net equation leaves the collision partners unspecified.

[PDF](fig2_assessments.pdf) · [SVG](fig2_assessments.svg) · [PNG](fig2_assessments.png) · [作図コード](source/fig2_assessments.py) · [Hの入力](../../../cases/h_mixed/config.yaml) · [H₂の入力](../../../cases/h2_thermochemistry/config.yaml) · [IAEA CollisionDB D108105](https://db-amdis.org/collisiondb/datasets/108105/)

## 図3　Arで生成された反応と電離エネルギーの採用

![探索深さ別のArの全8チャネルと、基底状態間の第一電離エネルギーの資料値・計算値](fig3_argon.svg)

電子衝撃電離・イオン弾性散乱・中性弾性散乱を選んだ例です。深さ1で電離により生じた2種類のAr⁺が、深さ2では新たな衝突相手になります。各枠は反応の片側に含まれる粒子を個数ごとに示し、自己ループは衝突の前後で参加粒子の内部状態と個数が同じ弾性枝を表します。設定した深さ3までに得た全8枝を表示し、この例では8枝とも納品されました。下段の計算は基底状態間の第一電離に対するものです。上段の微細構造分裂の値をこの計算から与えてはいません。

> **Figure 3. Argon reaction channels and first ionization energy.** (a) All eight channels in a search restricted to electron-impact ionization and ion or neutral elastic scattering. Boxes contain the full particle counts on each side. Loops denote elastic scattering. Depth is the first enumeration step. No additional channel appeared at depth 3. (b) The selected NIST ASD 5.12 ground-state reference is compared with a separate Psi4 1.10.2 Hartree–Fock endpoint calculation using aug-cc-pVDZ.

[PDF](fig3_argon.pdf) · [SVG](fig3_argon.svg) · [PNG](fig3_argon.png) · [作図コード](source/fig3_argon.py) · [Arの入力](../../../cases/ar/assessment_flow.yaml) · [NIST ASDの電離エネルギーと文献](https://physics.nist.gov/cgi-bin/ASD/ie.pl?biblio=on&e_out=0&format=0&shells_out=on&sp_name_out=on&spectra=Ar&unc_out=on&units=1) · [Ar IIの準位](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable6.htm)

## 図4　熱流体モデルに渡す標準反応量

![500から4000 Kまでの水素解離の標準反応エンタルピー・ギブズエネルギーと、同じ温度・標準圧でのJANAF表との差](fig4_thermochemistry.svg)

同じH₂(g) → 2 H(g)について、500–4000 Kの8点でΔᵣH°とΔᵣG°を一組として引き渡しました。各点で状態・量論・温度・標準圧・参照基準・採用モデルがそろっていることを基盤が確認しています。4000 KでΔᵣH°は +463.07 kJ mol⁻¹、ΔᵣG°は −31.01 kJ mol⁻¹となり、同じ反応でも二つの量の符号が異なります。右図はJANAFのH(g)の標準生成量を反応式に合わせて2倍し、引渡し値との差を示したものです。この比較が検証するのは指定8点での標準反応量です。反応速度や装置内の解離率を求めるには別のモデルが必要です。

> **Figure 4. Standard reaction functions for H₂(g) → 2 H(g).** (a) Paired standard reaction enthalpy and Gibbs energy exported at eight temperatures and a standard pressure of 1 bar, using seven-coefficient functions from NASA TM-4513 for both species. (b) Exported values minus twice the corresponding atomic hydrogen formation values in NIST-JANAF table H-001, in kJ per mole of H₂ dissociated. Lines connect evaluated points as guides to the eye.

[PDF](fig4_thermochemistry.pdf) · [SVG](fig4_thermochemistry.svg) · [PNG](fig4_thermochemistry.png) · [作図に用いた数表](fig4_thermochemistry.csv) · [作図コード](source/fig4_thermochemistry.py) · [NASA TM-4513](https://ntrs.nasa.gov/citations/19940013151) · [使用した係数の来歴](../../../registry/sources/nasa_thermochemistry_2026.yaml) · [NIST-JANAF H-001](https://janaf.nist.gov/tables/H-001.html)

## 再作成

開発ツリーのルートから実行します。図1にはGraphvizの `neato` を使います。図2–4の描画にはMatplotlib、図3の経路配置にはNode.jsと本基盤に同梱したGraphvizを使います。図3のAr設定を新たに実行するときはPsi4を実行できる環境を使ってください。保存済みの実行結果から描画だけをやり直すこともできます。[環境と計算の実行方法](../../computation_design.md)

```powershell
$fig = 'docs/figures/methods'
neato -n2 -Tsvg "$fig/source/fig1_workflow.gv" -o "$fig/fig1_workflow.svg"
neato -n2 -Tpdf:cairo "$fig/source/fig1_workflow.gv" -o "$fig/fig1_workflow.pdf"
pdftoppm -r 600 -png -singlefile "$fig/fig1_workflow.pdf" "$fig/fig1_workflow"
python "$fig/source/fig2_assessments.py"
rgen run --config cases/ar/assessment_flow.yaml --out ar_paper
python "$fig/source/fig3_argon.py" ar_paper
python "$fig/source/fig4_thermochemistry.py"
```

合冊PDFを更新する場合は、ReportLabとpypdf、およびDejaVu SansかSegoe UIの通常・太字フォントがある環境で `python "$fig/source/assemble.py"` を実行します。英文図注はこのページから読み出します。

図2はHの入力に断面積と速度係数の任意段を追加し、H₂は配布例のまま実行します。図3は同一の実行に保存された候補・深さ・方法別の値を使います。今回の計算環境はPsi4 1.10.2、1スレッド、メモリ1 GiBです。図4はH₂の入力から温度と納品要求を変更し、各点の `run → export → read_delivery` を経て、採用した組の成分を読み出します。これらは本文掲載用に構成した図で、通常の設定実行で出力する動的な経路図やHTMLの使い方は、別途[出力仕様](../../output_reference.md#単体図とオフラインhtml)にあります。
