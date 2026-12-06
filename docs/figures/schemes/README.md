# プラズマ反応セットの構築原理と判定フロー

基盤は、供給粒子から生成できる状態と反応式を列挙し、各枝に物理的な判定と根拠を結び、利用目的に応じた反応セットと科学量を引き渡します。機構の構築方法は図1–3、個々の結論に至る手続きは図4–6で追えます。[全6図と英文図注のPDF](reaction_schemes.pdf) · [既存の判定結果・数値比較の図](../methods/README.md)

| 論文で説明したいこと | 図・パネル |
|---|---|
| どんな入力を何に使える形で返すか | 図1a 電子衝突の断面積、図1b 気相解離の標準反応量 |
| 何を入力し、どの段階で何が決まり、どのファイルを使うか | 図2 基盤の入力・判定・採否・モデルへの引渡し |
| 状態と式をどう生成し、重複と探索の打切りをどう扱うか | 図3a 準位、3b 組成・電荷・量論、3c 構造編集、3d 深さと終了 |
| 状態・保存則・式整合でそれぞれ何が決まるか | 図4a 状態の同定・存在・電子束縛、4b 保存則、4c 過程と式の対応 |
| 熱力学と固有エネルギー、指定した入射条件の違い | 図5a 熱化学量、5b 反応自身の運動学的許容域、5c 指定点と許容域の比較 |
| 反応資料・断面積・速度係数をどの順路で評価するか | 図6a 反応資料、6b 断面積、6c 速度係数 |

## 図1　どんな反応セットとデータが得られるか

![原子状水素と電子から得る反応セットと電離断面積、分子状水素の解離式から得る標準反応エンタルピー](scheme1_concept.svg)

上段はHと電子を供給した探索です。H⁺を生む電離と、三つの粒子対の弾性散乱が得られました。曲がった矢印は弾性衝突で参加状態が保たれることを示します。右の3点は電離枝に結び付いた引渡し表から抜粋しました。下段は別の入力でH₂の解離式を明示した例です。水平線は反応物を基準にした標準エンタルピーを表し、500 K、標準圧1 barでH₂を1 mol解離する差は+438.5 kJです。装置内の反応頻度や濃度を求める段階は利用側のモデルが担います。

> **Scheme 1. From feed particles to model inputs.** (a) A bounded search starting from ground-state H and electrons yields one ionization channel and three elastic channels. Three entries from the ionization cross-section table are shown. (b) A separate input specifies net H₂ dissociation. The standard enthalpy difference at 500 K and 1 bar is given per mole of H₂ dissociated. Cross sections are from Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0, converted from square centimetres to square metres. The enthalpy uses NASA TM-4513 species functions.

[PDF](scheme1_concept.pdf) · [SVG](scheme1_concept.svg) · [600 dpi PNG](scheme1_concept.png) · [原子状水素の設定](../../../cases/h_mixed/config.yaml) · [分子状水素の設定](../../../cases/h2_thermochemistry/config.yaml) · [NASA TM-4513](https://ntrs.nasa.gov/citations/19940013151)

<a id="system-workflow"></a>

## 図2　反応セット基盤の入力・処理・出力

![上段に設定・初期資料から基盤、全候補の保存結果、モデルへの引渡しを配置。下段は供給状態、候補、判定済みの枝、選定集合の順に示す。](scheme2_workflow.svg)

上段は利用者と基盤の間で受け渡すファイルを示します。下段は中央の処理を展開し、設定により、供給粒子がどのように候補式、判定をもつ反応、納品集合へ進むかを左から右に示します。出力ファイルを中心に読む図と、実際の水素の入力をたどる図もあります。[3案の比較・参考にした論文図](alternatives/README.md)

| 工程 | 利用者が与えるもの | 次に渡るもの |
|---|---|---|
| 候補生成 | `case` の供給・必要に応じた明示式、`exploration` の過程と上限。`data.initial` に利用するローカルRegistryやsnapshotを指定する。 | 参加状態、反応の向き、粒子の役割、量論を持つ候補式 |
| 全候補の評価 | 保存則と式整合は常時検査する。`assessments` で状態・熱力学・エネルギー等の実行順と方法を選び、必要な参照点や衝突条件を与える。 | 各候補の命題別の結論、量・条件・根拠、不足した情報 |
| 資料取得・計算（破線） | 判定や納品が要求する対象・量に対して、`data.operations` や段内の計算方法を指定する。例は原子準位のNIST ASD照会、分子構造のPubChem照会、端点エネルギーの計算。 | 新しい科学記録や計算結果を同じ解析へ渡して再評価する。資料と計算をともに指定した場合は、資料値を得た場合も計算を試みる。 |
| 反応の選定 | `delivery` の採否条件、要求する物性、状態の分解能を適用する。 | 各候補の採否と理由、選択集合の中で供給から到達できた反応 |

`rgen run` の出力先には、全候補の科学記録をもつ `candidates/result.yaml`、判定別の表 `candidates/judgments/`、採否と理由を記録する `selection.csv`、採用式を載せる `delivered/reactions.csv` があります。`run.yaml` は試みた操作と成果物の実行記録です。`rgen export` で別ディレクトリに書き出す `delivery.yaml` は、反応と要求量を受け取るモデル側の入口です。必要な数表も一緒に渡せます。

図の主線は反応セットを作る利用経路です。特定の状態量だけを要求するときは供給や反応経路を必要とせず、同じ引渡し形式で受け取れます。保存後にローカルの断面積・速度係数を追加照合する操作は `rgen ingest` にあります。[設定の全体像](../../input_reference.md)・[出力仕様](../../output_reference.md)

> **Scheme 2. System boundary and reaction-set assembly.** (a) A run uses a study definition and the specified local evidence. Configured retrieval or calculation returns scientific records for reassessment. All candidates are retained in the saved analysis. A separate export supplies selected reactions and requested quantities to plasma or thermal-fluid models. (b) Search limits define the candidate equations. Assessments attach verdicts to every candidate. Delivery criteria and reachability of every reactant within the selected set determine which reactions are delivered.

[単体PDF](scheme2_workflow.pdf) · [編集用SVG](scheme2_workflow.svg) · [600 dpi PNG](scheme2_workflow.png) · [入力例](../../../cases/h_mixed/config.yaml) · [解析](../../../src/reactgen/pipeline.py) · [補完と再評価](../../../src/reactgen_workflow/runner.py) · [採否と到達性](../../../src/reactgen_workflow/work.py)

## 図3　状態と反応式を組み立てるアルゴリズム

![イオン準位への割当て、O₂の分割と電子数、同位体交換の結合編集、到達した状態を用いた展開](scheme3_generation.svg)

Arでは、核を保って電荷を変え、指定資料にある二つのAr⁺準位を別候補にします。O₂では、同じOとOの分割でも、断片に割り付けた電荷によって放出する電子数が変わります。¹HとD₂の例では、等価な二つのDのどちらと結合を作っても同じ有向チャネルになります。反応式は1件で、原子対応は2通り残ります。資料で特定できない生成物の内部状態は未指定として保持します。

図3dでは未処理の衝突対を浅い深さから取り出し、指定した規則で状態と式を提案します。既出のチャネルなら根拠や原子対応をまとめ、新しい枝なら登録します。新たに到達した状態のうち展開対象になるものを既存の粒子と組み合わせ、未処理の対に戻します。深さは供給から要した反応段数です。指定したArの3過程では深さ3までに調べる対が尽き、同位体交換では深さ1の上限で未展開の対が残りました。候補の生成だけから、その枝が実際に進む確率は決まりません。

> **Scheme 3. Generation of states and directed reaction equations.** (a) Ionization preserves the Ar nucleus and admits distinct ionic levels from the supplied records. (b) Fragment charges determine the outgoing electron count for the same oxygen partition. (c) Editing either equivalent D site gives one directed exchange channel with two atom maps. Product internal states are unassigned. (d) Pairs are expanded in order of depth. Equivalent channels are merged and new eligible states supply further pairs. The bounded Ar search reaches closure, whereas exchange leaves pending pairs at its depth limit.

[PDF](scheme3_generation.pdf) · [SVG](scheme3_generation.svg) · [600 dpi PNG](scheme3_generation.png) · [生成規則と探索](../../../src/reactgen/generate.py) · [分子グラフの編集](../../../src/reactgen/structure.py)

## 図4　状態整合・保存則・式整合

![Arの励起準位の同定、存在の根拠、電子束縛、気相式の元素・電荷の収支と励起方向を独立に確かめる手順](scheme4_state_balance.svg)

Ar(1s₅)はAr Iの励起準位を指すPaschen表記です。図4aの不足補完では指定した手元資料を先に照合し、不足した量に対応する取得操作が設定されているときだけ外部に照会します。例えば原子の電子項・準位にはNIST ASD、同定した気相・中性・基底種の構造にはPubChemを使い、取得後に対象と適用範囲を照合します。その名前がどの状態を指すか、どの記録が存在を支持するか、該当する基底一価陰イオンが電子を束縛するかは別の命題です。

図4bでは、気相式の両辺で量論係数を掛けた元素数・電荷・指定された核種を比較します。図4cでは、保存を満たす式でも、電子の役割と準位変化の向きが「励起」の宣言に合うかを別に調べます。比較に必要な端点が不足すれば向きは未確定です。保存則と式整合は常時検査し、状態の存在支持は状態段を実行したときに評価します。

> **Scheme 4. State assignment, conservation and equation consistency.** (a) The Paschen label 1s₅ identifies an excited Ar I level. Assignment, support for existence and, for ground-state monoanions, electron binding are distinct propositions. In the missing-data route, only configured sources are queried. The returned record is checked against its target and use. (b) The illustrated excitation conserves the argon nucleus and net charge. (c) The process check also requires matching particle roles and a positive internal level change for excitation.

[PDF](scheme4_state_balance.pdf) · [SVG](scheme4_state_balance.svg) · [600 dpi PNG](scheme4_state_balance.png) · [NIST Ar I準位表](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm) · [状態の根拠](../../../src/reactgen/state_support.py) · [過程と式の照合](../../../src/reactgen/process.py)

## 図5　熱力学・固有エネルギー・入射条件

![指定温度の熱化学量を採用する手順と、Ar励起の固有エネルギー許容域を指定点で調べる手順](scheme5_energy.svg)

熱力学段は反応の共通参照エンタルピーと、指定温度・標準圧の標準反応量を扱います。図5aのNASA7は資料の熱関数、RRHOは気相の剛体回転子・調和振動子モデルを使う計算経路です。両方を指定した場合は方法別の結果を保持し、各量の採用規則に従います。ΔᵣH°とΔᵣG°を組として引き渡すには、両方の採用結果の状態・量論・評価点・参照基準・モデルが整合する必要があります。

図5bの二粒子出口では、始終状態の内部エネルギー差から許される相対運動エネルギーの範囲を求めます。この範囲の有無は入射エネルギーを指定せず判定できます。図5cは同じ枝に、重心系の入射点を別々に与えた実行結果です。必要条件は10 eVで不成立、14 eVで成立しました。成立から励起確率や断面積の大きさは決まりません。

> **Scheme 5. Three energy-related questions.** (a) Standard reaction quantities for H₂ dissociation use a common temperature and standard pressure. Reference and calculation routes have separate outcomes. Paired delivery additionally checks the basis of the two selected quantities. (b) For electron-impact excitation of Ar(1s₅), a two-particle exit admits centre-of-mass energies at or above the 11.548 eV internal level gap. (c) Two runs give opposite necessary-condition verdicts at 10 and 14 eV for the same intrinsically allowed channel.

[PDF](scheme5_energy.pdf) · [SVG](scheme5_energy.svg) · [600 dpi PNG](scheme5_energy.png) · [熱化学モデルの受入](../../computation_design.md) · [組の整合](../../../src/reactgen/thermal_pair.py) · [衝突条件と判定](../../../src/reactgen/screening.py)

## 図6　反応資料・断面積・速度係数

![水素の電子衝撃電離について、チャネルの裏付けと断面積の利用可否、速度係数の直接資料と変換の違いを調べる分岐](scheme6_records.svg)

同じe⁻ + H(1s) → H⁺ + 2 e⁻を三つの問いで調べます。図6aは状態・量論・過程が一致する審査済みの宣言を照合します。図6bは局所資料の断面積について対象と測定量、単位、適用域を確認し、有効域内の表値を描いています。図6cの速度係数には独自の反応次数・単位・条件があります。この例では断面積は引き渡せますが、速度係数は未確定です。図中の積分は、規格化した電子エネルギー分布を用いて別途必要になる平均化を表します。この段は積分を自動実行しません。

> **Scheme 6. Three uses of local evidence for ionization of H(1s).** (a) A reviewed assertion supports the state-resolved channel. (b) The qualified cross-section table supplies values in its declared domain. (c) A direct rate coefficient is tested for order, units and conditions. With only a cross section, averaging additionally requires a normalized electron-energy distribution and a separate calculation. Solid branches show the example and dashed branches show alternatives. Tabulated fit values are from Janev and Smith (1993), IAEA CollisionDB D108105, CC BY 4.0, converted from square centimetres to square metres.

[PDF](scheme6_records.pdf) · [SVG](scheme6_records.svg) · [600 dpi PNG](scheme6_records.png) · [数値判定](../../../src/reactgen/numeric.py) · [断面積の取得・変更記録](../../../registry/sources/collisiondb_2026.yaml) · [D108105](https://db-amdis.org/collisiondb/datasets/108105/) · [IAEAのライセンス](https://db-amdis.org/collisiondb/licence/)

## 論文図から参照した表現

- 化学式の参加者とネットワークの対応を保ち、注目した枝に必要な情報を隣接させる配置は、Türtscher・Reiherの *Pathfinder* 図2を参照しました。本図では探索深さ・粒子の役割・採用量を表示しています。[原著](https://doi.org/10.1021/acs.jcim.2c01136)・[図2](https://arxiv.org/pdf/2209.04039#page=7)
- 図2はRePlaChemの図1でファイルと処理を区別する表現、RMGを用いたKreitzらの図1で情報源を主線に接続する配置を参考にしました。図3の結合編集の前後で原子の対応を保つ表現はZhao・SavoieのExtended Data Fig. 1を参照しました。[RePlaChem 図1](https://arxiv.org/pdf/2507.04401#page=6)・[RMGの図1](https://publikationen.bibliothek.kit.edu/1000161994/151301085#page=3)・[Zhao・Savoieの結合編集図](https://www.nature.com/articles/s43588-021-00101-3/figures/7)
- 短い準位線と矢印で状態間の関係を表す構成はMcMillin・ZachariahのAr準位図、電離反応式と対数軸の断面積曲線を隣接させる構成はJanev・Smithの水素電離図を参照しました。図4・5の矢印は電子衝突励起を表します。図1・6の断面積の出典はIAEA CollisionDB D108105です。[Ar準位図・図1](https://mrzgroup.engr.ucr.edu/sites/default/files/2019-02/1995_JAP_mcmillin.pdf#page=2)・[水素電離断面積・§1.2.1 p.29](https://www-pub.iaea.org/MTCD/Publications/PDF/Pub23vol4_web.pdf#page=41)

## 作図と再現

PDFはベクター原稿、SVGは文字と線を編集できる原稿です。各図の掲載幅は175 mmです。開発ツリーのルートで、Matplotlibと、本基盤の構造照合用依存を使えるPython環境から実行します。

```powershell
$src = 'docs/figures/schemes/source'
python "$src/overview.py"
python "$src/scheme3_generation.py"
python "$src/physical.py"
python "$src/scheme6_records.py"
```

図1は公開CLIで生成した水素の納品結果、図3は三つの公開解析例を使います。図2は設定実行と引渡しの入出力を示す模式図です。図2だけを再生成するには `python docs/figures/schemes/source/overview.py --figure workflow` を実行します。図4・5は固定した物理例を説明する模式図です。Ar励起の照合には、Arと電子を供給し、電子励起に限定して深さ1、`max_atoms: 1` とし、`registry` を読み込みました。任意の `collision.single` に `projectile_state: e`、`target_state: Ar`、`collision_energy_frame: com` と `collision_energy_eV: 10` または `14` を指定し、それぞれの判定を照合しています。図6の直接速度係数の枝は別入力への代替経路です。合冊はReportLabとpypdfを使い、`python docs/figures/methods/source/assemble.py --schemes` でこのページの英文図注から再生成できます。[入力仕様](../../input_reference.md)・[科学判断と物理前提](../../reaction_judgment_matrix.md)
