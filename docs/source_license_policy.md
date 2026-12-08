# 収録資料の出典と配布条件

この文書は、パッケージを配布する開発者と、反応や数値資料をモデル担当者へ渡す利用者向けです。前者は公開するファイルの範囲を、後者は採用記録ごとの原資料・原単位・利用条件を確認します。科学記録の審査資格は値の用途に対する判断であり、配布許諾は資料ごとに確認する事項です。[記録の出典と資格](registry_data_guide.md#出典と資格)

## 現行版の配布範囲

| 入手または作成するもの | 収録する資料と入口 |
|---|---|
| wheel | 解析・取得・計算CLI、正規結果と引渡しのschema、取得先台帳、描画資産と第三者notice。導入案内をパッケージの説明に収録 |
| ソース配布物（sdist） | 本体ソース、導入案内、入力・出力・科学記録・データ取得・計算・反応判定・配布条件の文書と、それらが載せる説明図のSVG、電子と基底Arの弾性散乱例。展開先の[導入案内](../README.txt)から実行。説明図のうち反応資料の図にはIAEA CollisionDB D108105（CC BY 4.0）の断面積表を描き、載せている文書に出典と単位換算を記載する |
| 解析後の引渡し | その実行で採用した反応、要求した量、その値を解釈・再利用するための出典・数表等。内容は実行ごとに確かめる。[引渡し仕様](output_reference.md#反応セットと科学量の引渡し) |

sdistの弾性散乱例は、Ar基底状態の帰属と出典を明示した独立の状態記録を使います。開発ツリーの研究用Registry、他の入力例、テスト、設計作業記録、外部取得の作業領域は配布範囲外です。開発ツリーでは `registry/SOURCES.md` から個別の原典、適用範囲、未確認の権利を確認できます。[例の設定](../cases/elastic/config.yaml)・[例の状態記録](../cases/elastic/argon_state.yaml)・[NIST Ar I準位表](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm)・[ソース配布設定](../MANIFEST.in)・[パッケージ設定](../pyproject.toml)

### コードと描画資産

本体のライセンス本文とライセンスを宣言する配布メタデータは未整備です。本体を一般公開する場合、利用・改変・再配布条件の決定は権利保有者が行います。配布する版はソースリビジョン、配布物の内容はSHA-256で特定できます。[PyPAのライセンス記述](https://packaging.python.org/en/latest/guides/licensing-examples-and-user-scenarios/)

オフライン描画資産にはViz.js、Graphviz、Expatの版とそれぞれのライセンス本文が付属します。RDKitは構造照合に使う任意依存です。別途そのバイナリを配布する場合には、採用した版のライセンスと第三者noticeを参照します。[描画資産の第三者notice](../src/reactgen/figures/web/THIRD-PARTY.txt)・[RDKitのライセンス例](https://raw.githubusercontent.com/rdkit/rdkit/Release_2024_09_6/license.txt)

## 出典と利用条件の確認

引渡しでは、まず実際に渡る値・式・数表・原本を特定します。各項目に原資料の版・識別子、元単位と行った変換、適用条件を結び付け、原本がある場合はそのハッシュを確認します。取得先台帳はアクセス方法を示し、個々のデータの出典は科学記録に残ります。[取得・照合・保存](data_sources.md)・[取得先台帳](../src/acquire/source_catalog.yaml)

原資料の条件は、利用する対象と使い方について確認します。個々の数値、選択・配列された反応集、図表や文章、原PDFでは渡す内容が異なります。確認した許諾に応じて原著者・提供DB・版・変更点を明示し、必要なnoticeを添えます。NISTのStandard Reference Dataにも資料固有の権利表示があります。[米国著作権局 Circular 33](https://www.copyright.gov/circs/circ33.pdf)・[NISTのSRD方針](https://www.nist.gov/open/copyright-fair-use-and-licensing-statements-srd-data-software-and-technical-series-publications)
