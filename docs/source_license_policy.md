# 収録資料の出典と配布条件

この文書は、本体を配布する場合と、研究用Registryや解析結果に含まれる第三者資料を渡す場合に、確認する範囲を示します。値の科学的な適用条件、審査資格、原本の完全性、再配布の条件は、いずれも実際に使う記録に対応させます。[記録の出典と資格](registry_data_guide.md#出典と資格)

## 現行版の配布範囲

wheelとソース配布物（sdist）には、本体コード、結果・引渡しのスキーマ、取得先台帳を含めます。sdistには利用文書と資料なしで実行できる弾性散乱の入力例も含めます。研究用Registry、取得作業領域、fixtureは開発ツリーに置きます。構成の確認先は `MANIFEST.in` と `pyproject.toml`、ビルド・導入の確認手順は品質文書です。[配布物の確認](quality.md#配布物の確認)

開発ツリーには本体のライセンス本文と配布メタデータでのライセンス宣言がありません。一般公開に向けた利用・改変・再配布条件は権利保有者が決定し、本文と配布メタデータに記載します。外部に渡す版はソースリビジョンと成果物のSHA-256で特定します。本体の版と保存形式の版は別です。[PyPAのライセンス記述](https://packaging.python.org/en/latest/guides/licensing-examples-and-user-scenarios/)

## 出典と利用条件の確認

配布する数値・式・数表・原本を特定し、出典、適用条件、審査資格、利用許諾をそれぞれ確認します。数値事実、原資料が選択・配列した反応集成、表や説明文、原PDFでは判断が異なります。公開閲覧、出典の引用、Text and Data Miningの許諾は、それぞれが対象とする利用範囲を確認します。[米国著作権局 Circular 33](https://www.copyright.gov/circs/circ33.pdf) · [NIST SRDの取扱い](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications)

渡す記録には原資料の版、元ID、原単位・変換、原本のSHA-256、適用条件、必要なnoticeを対応づけます。以下の開発ツリー内のリンクから、Registryの出典（`registry/sources/`）とnotice（`registry/data_notes/`）を辿れます。別途配布する研究用Registry、snapshot、数表付きの引渡し結果も、この確認の対象です。公開可能と確認した資料だけの結果を渡す場合は、その資料集合を明示して解析します。[反応データの帰属記録](../registry/data_notes/reaction_data_attribution.txt) · [引渡し形式](output_reference.md#反応セットと科学量の引渡し)

取得先台帳はアクセス方法と出典の確認先を案内します。科学的な使用条件と再配布条件は下の各出典で確認します。Canteraは実行時依存に含まれません。係数の由来としてのCantera noticeは、対応する資料を渡す場合に保持します。[取得先台帳](../src/acquire/source_catalog.yaml) · [取得・照合・保存の手順](data_sources.md)

## 反応数値の出典と適用条件

| 由来 | 開発ツリーの記録で用いる範囲 | 配布時に確認する資料 |
|---|---|---|
| CollisionDB D108105 | H(1s)を電子電離してbare H⁺を生成する積分断面積。配布されたfitの数表をcm²からm²に換算。数表の軸は13.6–100000 eV、宣言されたfit範囲は13.601–100000 eV。1.3%はfitのRMS偏差。 | CollisionDBの一般条件は明示例外を除きCC BY 4.0。収録元の保存記録では個別例外の宣言を確認していません。Janev・Smith、CollisionDB/IAEA、ライセンス、変換を記録します。[CollisionDBの方針](https://db-amdis.org/collisiondb/licence/) · [取得記録とSHA-256](../registry/sources/collisiondb_2026.yaml) |
| Pateau 2014 | 表III・VIIのR38–50、R119–137に対応し、原資料の汎用式を参加種に展開した記録を含む。温度・圧力の適用域と2→1会合の安定化は未確認。単分子R138は表の次元と反応次数の対応を確認できず、現行の収録数値から外しています。 | 元の反応集成に対する個別の再配布許諾は未確認。[論文](https://doi.org/10.1116/1.4853675) · [AIPの再利用方針](https://publishing.aip.org/resources/researchers/rights-and-permissions/permissions/) |
| Son 2014 | Table 1のR21–60に対応する二次のモデル係数。気体温度700 Kの点に限り、会合の安定化は未指定。 | 元の表の集成に対する個別の再配布許諾は未確認。原行と単位換算を記録します。[論文と権利案内](https://link.springer.com/article/10.1007/s11090-013-9513-1) · [Table 1](https://spl.skku.ac.kr/_res/pnpl/etc/2014-02.pdf) |
| Gaucherel・Rowe、Williams、Wildt | Gaucherel・RoweおよびWildtから採った総過程の係数は、個別準位への分岐を含まない。原アブストラクトから確定できない測定温度、内部状態人口、生成物分岐は保留。Williamsの値は該当レコードの適用条件を使う。 | 数値の由来と換算を記録します。元図表の転載と数値の表現方法は、実際に渡す資料に合わせて確認します。[帰属記録](../registry/data_notes/reaction_data_attribution.txt) · [Elsevierの再利用方針](https://www.elsevier.com/about/policies-and-standards/copyright/permissions) |
| Shuman、Chen | Shumanは300 Kの熱電子によるSF₅付着、ChenはO⁺＋O₂に関する記録。 | 個別値の出典を保持します。元記事と集成の包括的な許諾は未確認です。[帰属記録](../registry/data_notes/reaction_data_attribution.txt) · [AIPの再利用方針](https://publishing.aip.org/resources/researchers/rights-and-permissions/permissions/) |
| JPL 25-1・19-5 | 25-1のO(¹D)消光式を使用。O₂では100–400 K、N₂では100–675 K、CO₂の温度依存fitでは200–354 K。O₂の係数は総消失率と分岐割合を使った名目値で、O(³P)の全Jを対象とする。 | 25-1のCaltech著作権表示を確認します。収録範囲は選択した評価値・派生式と出典宣言です。原本のハッシュと原単位・分岐を記録します。[25-1 Table 1A・Notes A3/A7/A12](https://science.jpl.nasa.gov/documents/1503/NASA_Data_Evaluation_20.pdf) · [19-5の案内](https://jpldataeval.jpl.nasa.gov/) · [JPLの方針](https://www.jpl.nasa.gov/caltechjpl-privacy-policies-and-important-notices/) |

断面積のfitの偏差、測定の不確かさ、推薦値の精度は区別します。Ar(4s)のpoolingはPenning過程として扱い、集約した4準位の人口は未確認です。SF₆の中性解離のうちSF₅＋FとSF₄＋2Fの値は予想値で、SF₃の検出開始は複数の出口を含みます。これらの条件は、式の保存則や過程の整合と分けて評価します。[Arの原論文](https://doi.org/10.1088/1361-6595/ac3ba1) · [Christophorou・OlthoffのTable 21](https://srd.nist.gov/jpcrdreprint/1.1288407.pdf)

## 物性と分光の出典

### 熱化学、物性ライブラリ、NISTの数値

| 資料 | 収録する値と参照条件 | 出典とnotice |
|---|---|---|
| NASA TM-4513の気相NASA7・形成量 | 元の気相標準圧は1 bar。形成量はfit範囲が298.15 Kを含む中性基底種の導出値。N⁺・O⁺・O₂⁺では電子熱化学規約を未確認としてfitを `imported` にし、形成量の導出を保留。 | [NASA原資料](https://ntrs.nasa.gov/citations/19940013151) · [取得・対象別記録](../registry/sources/nasa_thermochemistry_2026.yaml) · [Cantera BSD notice](../registry/data_notes/Cantera-LICENSE.txt) |
| Ar・O₂の独立NASA7 | `air.yaml` のArは300–5000 K、O₂は200/1000/3500 Kの区分。圧力は参照圧規則による1 atm。異なるfitは独立記録。 | [Cantera 3.2.0 air.yaml](https://github.com/Cantera/cantera/blob/v3.2.0/data/air.yaml) · [同版の参照圧規則](https://cantera.org/3.2/yaml/species.html) |
| ATcT v1.228 | 炭素・酸素・フッ素系、Cl₂とCl、NF₃系、SiH₄系の選択した気相端点に、元素標準状態基準の0 K形成量を収録。個別の公表不確かさを保持し、反応差の信頼区間には共分散など別の根拠が必要。 | [Ruscic・Bross、版固定データ](https://atct.anl.gov/Thermochemical%20Data/version%201.228/) · [Cl₂](https://atct.anl.gov/Thermochemical%20Data/version%201.228/species/?species_number=11) · [Cl(²P₃/₂)](https://atct.anl.gov/Thermochemical%20Data/version%201.228/species/?species_number=2311) |
| NIST WebBook・CCCBDB・ASD・Handbook | 個別に選んだ数値と出典。SRD 69、101、78、108を区別し、原資料で確認した版を保持。 | [WebBookの権利表示](https://webbook.nist.gov/chemistry/contact/) · [CCCBDB](https://cccbdb.nist.gov/) · [ASD](https://www.nist.gov/pml/atomic-spectra-database-contents) · [NIST SRD notice](../registry/data_notes/NIST-SRD-NOTICE.txt) |
| chemicals | 熱化学・双極子・衝突半径等の個別値。databankや版が未確認の値では、現在の同値だけから出典を確定しない。 | [chemicals MIT notice](../registry/data_notes/chemicals-LICENSE.txt) |
| mendeleev | 原子質量・IE・EA・分極率と単位変換。確認したv1.2.0のソフトウェアとデータのnoticeを別々に保持。 | [ソフトウェアのMIT notice](../registry/data_notes/mendeleev-LICENSE.txt) · [データのMIT notice](../registry/data_notes/mendeleev-data-LICENSE.txt) |
| PYroMat | CF、CFO、FOの300 K理想気体エンタルピー評価値。プログラムや係数ファイルは配布対象外。 | [元評価のライセンス](https://raw.githubusercontent.com/chmarti1/PYroMat/master/LICENSE.txt) |

ATcTから収録するのは個別の値と書誌情報です。元本文、データベース表、共分散表は収録範囲外です。Cl₂とClの0 K値を使うときも、核種別の解離値と有限温度の係数は別の範囲で扱います。[形成エンタルピーの入力条件](registry_data_guide.md#形成エンタルピーの参照)

### 状態と準位を確認した範囲

- Ar・Ar⁺とO・O⁺の基底準位とIEはASDに照合しています。Ar Iの4s個別準位、Ar IIの微細構造準位、O Iの³P₁・³P₀・¹S₀は対応する気相基底からの差です。Ar(4s)・O(³P)の集約状態は別の対象です。O(¹D₂)はASDとHandbookの対応を確認し、原宣言に誤差の記載がない場合は不明とします。[ArのASD電離表](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=Ar&units=1) · [OのASD電離表](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=O&units=1) · [Ar I](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm) · [Ar II](https://pml.nist.gov/PhysRefData/Handbook/Tables/argontable6.htm) · [O I](https://physics.nist.gov/PhysRefData/Handbook/Tables/oxygentable5.htm)
- O₂・F₂の化学式IDはWebBookの構造と照合したSMILESを保持します。基底O₂の断熱IEは12.0697 ± 0.0002 eV、基底O₂から基底Oを2個作る解離のD₀は41269.19 ± 0.10 cm⁻¹です。通常同位体の該当端点を指します。元構造ファイル、数表、図、論文本文は収録範囲外です。[O₂の分光定数と基底状態](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Units=SI&Mask=1000#Diatomic) · [O₂の評価IE](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Mask=864) · [Wang・Gong・Moの原論文情報](https://pubmed.ncbi.nlm.nih.gov/38647301/) · [F₂](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782414)
- O₂とNFの選択した電子項では、WebBookの公称電子項に対する0–0帯原点とSMILESを記録します。NFのa¹Δ・b¹Σ⁺を含み、細かなJや同位体別準位には対応する分光記録を使います。検証したExoMol準位の根拠は同一データセットの原著と配布資料です。[O₂](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7782447&Mask=1000) · [NF](https://webbook.nist.gov/cgi/cbook.cgi?ID=C13967061&Mask=1000) · [ExoMol](https://www.exomol.com/data/)
- NF₃の基底電離には、Bentleyらの理論値と分光帰属の再評価を取り込んだATcTを用います。従来の光電子帯の観測開始値と最低振電状態間の断熱差を区別します。[Bentleyらの原論文](https://pubmed.ncbi.nlm.nih.gov/40184629/)
- SiH₄系ではATcTの気相0 K形成量と、個別に帰属を確認した電離・光脱離・分光値を使います。SiH₂の一重項と三重項は別端点で、SiH₄の断熱IEは親イオンの観測と最低イオン成分の帰属に対応します。NF₃のν₂とSiH₄のν₄は主同位体種の気相振動バンド原点です。個別の回転準位・指定同位体・状態人口には別の資料が必要です。[Berkowitzらの光電離](https://doi.org/10.1063/1.452213) · [CoudertらのSiH₂分光](https://doi.org/10.1039/D5CP00558B) · [NF₃の分光](https://doi.org/10.1155/2013/813249) · [SiH₄の分光](https://doi.org/10.3390/molecules30091992)
- CF₄、CF₃、COF₂の基底状態には、形成量とは独立した気相分光による状態同定と書誌情報を保存します。[CF₄の赤外分光](https://doi.org/10.1080/00268976.2022.2093285) · [CF₃のマイクロ波分光](https://doi.org/10.1063/1.444279) · [COF₂のマイクロ波分光](https://doi.org/10.1016/0022-2852(74)90226-4)

物理量の違いは、原資料が指定する対象・参照とともに確認します。[科学量の定義と反応エネルギー](registry_data_guide.md#科学量の定義と反応エネルギー) · [IUPACのEA](https://goldbook.iupac.org/terms/view/E01977) · [NISTの垂直／断熱IE](https://cccbdb.nist.gov/adiabaticx.asp) · [IUPACの出現エネルギー](https://goldbook.iupac.org/terms/view/A00421)

## 未収録資料と確認待ち

LXCatの数値表は収録対象外です。公式方針は利用者自身による取得と元データの引用を案内し、第三者の再配布を許可していません。NIST SRD 107のASCII表とCC BY-NC 4.0で公開された酸素workbookは参照資料です。実際の資料に付いた権利表示を確認します。[LXCat再配布方針](https://us.lxcat.net/instructions/redistribution.php) · [SRD 107](https://doi.org/10.18434/T4KK5C) · [酸素workbook](https://doi.org/10.60893/figshare.jpr.30850013)

CollisionDB D2984は解離性励起で、束縛したH₂励起種または生成Hの準位別係数との対応は保留です。D109777は元宣言と文献の対象が不一致のため、数値採用を保留しています。[CollisionDB取得記録](../registry/sources/collisiondb_2026.yaml)

RDKitはローカルのSMILES処理用の任意依存です。ソフトウェアやバイナリを別途同梱する場合は、その版のBSD 3-Clauseと第三者noticeを確認します。[RDKit公式ライセンス](https://raw.githubusercontent.com/rdkit/rdkit/Release_2024_09_6/license.txt)
