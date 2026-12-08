# データ取得・照合・保存

解析に使う状態、反応、物性の資料を用意する手順です。最初に、どの状態や反応について、どの量・条件を調べるかを決めます。たとえば、基底Arの電子項、Arの電離エネルギー、電子によるAr電離の断面積はそれぞれ異なる要求です。手元の資料が対応すればそのまま評価でき、不足分には対象・量に対応する取得先を指定できます。[科学記録の書き方](registry_data_guide.md)・[判定レイヤー別の入力](input_reference.md#判定レイヤー別の入力)

## 操作の選び方

| 目的 | 入口 | 操作後に読むもの |
|---|---|---|
| 手元の資料で解析する | 設定の `data.initial`、直接解析の `--evidence` | 正規結果の判定と `quantity_results`。明示したRegistry・snapshot・overlayを評価。指定パスや形式が不正なら入力エラー |
| 不足分を外部DB・ローカル物性ライブラリで補う | `rgen run` の `data.operations` または独立した `acquire` の取得先コマンド | 設定実行は `rgen needs RUN`、独立取得は `attempts.yaml` と `snapshot.yaml` |
| 公開ファイルを入手し、原本を共通形式へ変換する | `acquire fetch` と、その原本形式に対応する変換コマンド | ダウンロードは `acquisition.yaml` と原本、変換は科学記録と対象別の結果 |
| 元資料の名前や反応式を保存済みの候補へ対応づける | `rgen ingest SNAPSHOT --result RESULT --out CASE` | 照合済みの `overlay.yaml` と保留の `review_queue.yaml` |
| 同定済み資料を次回も利用する | `rgen adopt INPUT --registry DIRECTORY`、または設定実行の `data.persist` | 登録先と件数、保留。次の実行でそのRegistryを `data.initial` に指定 |
| 登録資料の構造と反応式の元素・電荷収支を点検する | `rgen check --registry DIRECTORY` | 形式または収支の不整合 |

`data.initial` の省略時は初期資料が空です。保存場所から出典の採否や供給状態は決まりません。科学記録の候補範囲は原則として `reference_only` で、探索候補を追加するには候補定義が必要です。外部ファイルの保存、反応との照合、記録の審査、指定用途での採用はそれぞれ別の結果を返します。[対象と候補定義](registry_data_guide.md#対象と反応)・[出典と資格](registry_data_guide.md#出典と資格)

## 用途別の取得元と参照

手元の資料と実行時の取得先には別々の識別子があります。たとえば `source: asd` はNIST ASDから電子状態の帰属と準位を取得する操作です。既にRegistryに収録されたASD由来の電離エネルギーは、初期資料として利用できます。

![判定レイヤーごとに、左に読む資料と取得先、右に値を補える計算を並べた全体像](figures/00_overview/00_overview.svg)

図の左列は、各判定レイヤーがどの資料を読むかを示します。円筒は `data.initial` で読むRegistry・snapshotの記録、紙の形は事前に変換して読む原本（NASA7・CHEMKIN、ExoMol）です。破線の枠の地球はオンライン照会（PubChem、NIST ASD、WebBook）、本はローカルライブラリ（mendeleev、chemicals）で、どちらも `data.operations` で指定したときだけ取得します。反応資料・断面積・速度係数の段は、読み込んだ記録だけを照合します。

| 取得方法 | 取得先（設定名・コマンド名） | 判定・処理に使える範囲 |
|---|---|---|
| オンライン照会 | PubChem PUG REST（`pubchem`） | 気相の中性基底状態について、対象に照合できる結合構造と質量。CIDだけ取得した場合は同定の手掛かりとして保存。分子の電子項・多重度には個別の根拠が必要。 |
| オンライン照会 | NIST Atomic Spectra Database（`asd`） | 状態整合には対応する原子・原子イオンの電子項・J、エネルギー判定には同じ電荷段階の準位差。設定実行で既存の励起状態名に帰属を付けるには原表の行IDを指定。 |
| オンライン照会・保存HTML | NIST Chemistry WebBook（`webbook`） | 気相中性基底種の生成エンタルピー、電離エネルギー、電子親和力。生成量は熱力学に、電離・付着の端点に合う値はエネルギー判定に使う。親中性種の電子親和力は基底陰イオンの束縛評価にも使う。 |
| オンライン照会・保存HTML | NIST CCCBDB（`cccbdb`） | 気相中性基底の分極率。DNT向けの衝突対物性など、分極率を必要とする用途に指定。 |
| ローカルライブラリ | mendeleev（`atoms`） | 中性基底原子の電離エネルギー・電子親和力・分極率。 |
| ローカルライブラリ | chemicals（`chemicals`） | 熱力学に使う気相中性基底種の生成エンタルピー、輸送用の双極子モーメント・衝突半径。標準エントロピーと井戸深さは原記録として保存。 |
| 原本を事前変換 | Cantera形式のNASA7（`nasa`）、CHEMKIN THERMOのNASA7（`chemkin`） | 種別の熱化学係数。温度範囲・標準圧・参照の合う係数から指定点の反応ΔH°・ΔG°を算出。`chemkin` の変換対象はTHERMO部。 |
| 原本を事前変換 | ExoMol（`exomol`） | 対応する二原子分子の準位差。同位体・データセット・基底行と対象行を指定して励起・緩和の端点に使用。 |

独立した `acquire` でNASA・CHEMKIN・ExoMol原本を変換したら、その `snapshot.yaml` を `data.initial` に指定します。反応資料、断面積、速度係数の判定は読み込んだチャネル記録・数表を対象にします。たとえば研究用RegistryにはIAEA CollisionDB D108105のH電子電離断面積と、JPL評価のO(¹D)消光速度係数が収録されています。追加の資料は共通形式で指定し、保存済み反応への照合もできます。[数値記録の形式](registry_data_guide.md#反応とdataset)・[保存済み結果との照合](#保存済み結果との照合)

### 取得先と結果の確認

`acquire sources` はオフラインで取得方法と対応量を表示します。`acquire sources --for Ar electronic_state_assignment` は、追加の検索設定なしで基底Arの電子項を照会できる取得先を示します。`record_provider` は取得した記録の出典名です。例えばWebBookの操作名は `webbook`、原記録の出典名は `nist_webbook` です。[取得先台帳](../src/acquire/source_catalog.yaml)

取得先コマンドは新規または空の出力先を使います。`attempts.yaml` には対象・量ごとの試行、`snapshot.yaml` には得られた科学記録が入ります。終了コード0は少なくとも一つの `produced` があり、`failed` がない場合です。1はその条件を満たさず結果を保存した場合、2は入力エラーなどで操作が成立しない場合です。`fetch` の結果は[ファイル取得とローカル変換](#ファイル取得とローカル変換)で説明します。

| 結果 | 対象・量について確認できること |
|---|---|
| `produced` | 原資料の宣言を取得できた。指定条件への適用・審査結果は解析で確認する |
| `not_found` | 照会した資料は該当する記録を返さなかった |
| `not_supported` | その取得先が扱える対象・量の範囲を外れる |
| `identity_unresolved` | 原資料の対象・参照と要求の対応を確定できなかった |
| `failed` | 通信・応答形式・依存関係などの理由で取得・変換に失敗した |

## 設定実行と取得失敗

既定の `when: missing` では、まず初期資料で要求を評価し、不足した対象・量に対応する操作を実行します。次の設定は、供給する分子の構造が必要なときにPubChemを使う例です。`inputs.queries` は照会時の検索名を補い、他の状態も対象に含めます。`inputs.species` は操作を特定の対象に限る場合に使います。

```yaml
case: {gases: [C2H6O], structures: {C2H6O: {from: evidence}}}
exploration: {families: []}
assessments: [{layer: state}]
data:
  initial: [registry]
  operations:
    - id: molecular_structures
      for: [state]
      operation: acquire
      source: pubchem
      inputs: {queries: {C2H6O: ethanol}}
```

`registry` を設定ファイルからの相対パスで用意し、構造照合にはRDKitを導入します。`{from: evidence}` は適格な構造を一意に解決できたときに供給粒子へ結び付けます。同組成の異性体から供給種をあらかじめ指定する場合は、たとえばエタノールを `case.structures: {C2H6O: 'CCO'}` と明示できます。[取得要求の対象と検索名](#取得要求の対象と検索名)・[PubChemのエタノール](https://pubchem.ncbi.nlm.nih.gov/compound/702)

```powershell
rgen check --config ethanol.yaml --show-sources
rgen run --config ethanol.yaml --out ethanol_result
rgen records ethanol_result --target C2H6O --quantity structure_identity --detail
```

段全体の補完は操作の `for`、特定の量に使う取得方法は判定段の `reference.acquire` で指定します。同じ検索は一つの操作IDを参照します。操作の `always` は、対応する要求があれば初期資料で充足していても取得する指定です。DBと計算を併用する場合の実行と採用は[熱力学・エネルギーの判定方法](input_reference.md#熱力学エネルギーの判定方法)を参照してください。

`rgen check --config FILE --show-sources` では取得先・アクセス経路・原本の指定などを確認できます。`rgen needs RUN --format text` は今回実行した操作を示します。`run.yaml` の `operation_activity` では対象となった要求数とジョブ数、`providers` 内で各要求、準備、試行、成果物をたどれます。照会が終わっても電子項が審査待ちの場合があります。帰属を引渡しの必須量にしたい場合は `delivery.quantities.targets` に指定し、記録と不足理由を確認します。[実行記録の読み方](output_reference.md#実行記録)

設定実行では、保存ページと取得manifest、そこから参照するHTTP原本を準備時に特定します。実行時に同じ内容を確認して変換し、変更されていれば再準備が必要です。公開DBの通信では未収録（HTTP 404）、応答形式の異常、通信失敗を区別します。`acquisition.http_attempts` から各試行の応答原本を参照できます。補助応答だけが失敗した場合には、得られた宣言と失敗理由をそれぞれ保存します。[通信処理](../src/acquire/http.py)

## 取得要求の対象と検索名

`chemicals`、`cccbdb`、`pubchem`、`webbook`、`nasa` の種入力には、種名または対象宣言のYAML配列を使えます。対応する入口に現行の `result.yaml` を渡すと、保存状態から対象を読み取ります。次はPubChem用の例です。

```yaml
- {id: O2@ground, query: oxygen}
- {id: CO2@ground}
```

原資料の検索名は物理対象とは別です。組成・電荷・相・内部状態をIDと揃え、必要に応じて異性体・核種を識別する構造を指定します。PubChemの検索は明示した `query`、構造識別子、対象IDの化学式の順に選びます。取得時の依頼は `source_declaration.acquisition.request`、取得元の名称・組成・構造は `source_identity` で確認できます。別の異性体や核種を同じ対象へ結び付ける根拠に、化学式の一致だけを使うことはできません。[状態と物性](registry_data_guide.md#状態と物性)・[PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/docs/pug-rest)

PubChemの `identity.yaml` は結果を原対象ごとに記録します。`records_staged` は原資料に対応する科学記録を作成した場合、`identity_only` はCIDなど名称対応だけを保持した場合です。組成不一致は `wrong_compound`、対象の照合ができない場合は `unresolved` です。照合した完全SMILESの `structure_identity` と、質量の資格は独立に評価します。検索・返答・照合後の対象を区別し、精密化された対象は `identified_target` に記録する場合があります。

## ファイル取得とローカル変換

`acquire fetch SOURCE_ID --catalog CATALOG.yaml --out WORK` は、台帳の `sources` で該当する `source_id` に指定したHTTPSの `file` を取得します。同梱台帳が案内するDBの検索には各DBの取得コマンドを使います。手元の台帳に版番号を書く場合は `schema_version: 3` です。取得能力の表示項目は実装から生成されます。

`acquisition.yaml` で `status: downloaded`（終了コード0）を確認し、`file` が指す原本を対応する変換へ渡します。終了コード1では未収録・失敗・直接取得対象外の理由を確認できます。HTTP応答は試行ごとに追跡でき、同一内容は原本を共有します。変換時には隣の取得記録とファイル名・SHA-256を照合します。取得元を `acquisition.source_manifest` に保持し、変換に使った原本・数表を保存してからsnapshotを発行します。移設するときは、記録が参照する原本も一緒に移します。[原本の記入形式](registry_data_guide.md#出典と資格)・[ファイル取得処理](../src/acquire/download.py)

## 取得先固有の入力

### NIST WebBook

```powershell
acquire webbook SPECIES.yaml --out work/webbook
acquire webbook SPECIES.yaml --page PAGE.html --out work/webbook-local
```

例えば `[{id: N2, query: C7727379}]` を種入力に使います。保存ページからの変換は一対象ずつです。中性・気相・基底対象についてHf・IE・EAを変換し、値・単位・不確かさ・方法・注記・参考文献と元HTMLを保持します。Shomate熱関数や出現エネルギーは対応するHf・IE表とは区別します。個別のIE/EA測定行で原資料の状態確認が必要なものは `source_state_unconfirmed` を保持します。垂直・断熱の宣言は定義として残します。

明示した構造は元のInChI、物質名、掲載別名に照合し、多原子分子の出典構造を化学式だけの対象へ転記するには同一性の根拠を要します。形成量の参照温度・圧力は原資料の宣言を引き継ぎます。CAS/URIは物質への参照です。測定行の公式IDがない場合は科学内容から行を識別し、生成の規則を原宣言に残します。[WebBook公式説明](https://webbook.nist.gov/chemistry/guide/)

### 熱力学原本の導入

```powershell
acquire nasa SPECIES.yaml --file THERMO.yaml --source-phase gas --standard-pressure-pa 100000 --out work/thermo
acquire chemkin THERMO.dat --standard-pressure-pa 100000 --out work/chemkin
```

上の標準圧は、原資料で1 barを確認したときの指定例です。NASA YAMLは各 `thermo.reference-pressure`、原本全体の `reference-pressure`、または対応する明示圧を使います。原本全体の圧力と明示入力が矛盾する場合は拒否します。相は各種や原本全体の宣言を確認します。未記載の相を原資料で確認できるときは `--source-phase` で指定します。Cantera実行環境は導入先の要件ではありません。

NASA YAMLでは原名が種・状態の文法で読めるときは、組成、電荷、相、構造、内部状態の明示欄と一致することを確認します。`AR` や `Ar(+)` など確認済みの表記は共通対象へ対応します。明示された励起・振動・回転状態は別の対象で、`query` は原名を選ぶために使います。明示SMILESは組成・電荷・核種とグラフ同値性を検証します。

型・形式の不正は入力エラーです。不一致が確認された対象は `not_supported`、構造照合に必要な情報が揃わない場合や適格候補が複数ある場合は `identity_unresolved` です。原資料の内部欄が互いに矛盾する場合は該当行を採らず、他に適用できる行があれば取得に使えます。非採用の宣言と理由も取得情報に残します。取り込んだNASA7は `imported` の参照記録です。

CHEMKINでは45列目のG/L/Sを相として保持し、種ごとの中間温度欄が空白ならTHERMOの共通温度行を参照します。原資料で未確認の標準圧は未確定として保持します。現行の熱モデルはNASA7が対象で、NASA9やShomateは別形式です。[NASA7の記入事項](registry_data_guide.md#量ごとに必要な情報) · [CHEMKINの公式形式](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/chemkin_in/ckin_therm_sec_defaut.html)

### ASDの掲載準位

元TSV、query URL、SHA-256、準位ごとの注記・不確かさ・参考文献を保存します。半経験・計算由来を示す括弧と、疑義や未知基準を示す `?`、dagger、`+x` 等を区別します。絶対基準を確定できる掲載準位から概要を作り、Jが不明なE1候補は保留します。

気相単原子の基底項を調べるには、`delivery.quantities.targets` に `{target: F+, quantity: electronic_state_assignment}`、`data.operations` に `{id: ground_terms, operation: acquire, source: asd, for: [delivery]}` を指定します。計算が同じ帰属を必要とするときは端点ごとに要求を作ります。ASDの一意のゼロ準位と電荷段階を裏付ける電離限界から、配位・項・J・原行・応答の内容参照を保存します。取り込んだ記録の状態は `imported` です。計算の自動入力には、同定できた同一対象の `electronic_state_assignment` を審査した記録を使用します。取得の許可だけでは審査を通過しません。開発ツリーの研究用RegistryにあるF・F⁺の例はNISTの既審査の帰属を使用します。

状態整合の調査として使う場合は `assessments` に `{layer: state}`、操作には `for: [state]` を指定します。基底項は探索対象から取得し、`inputs: {species: [F+]}` で電荷状態を絞れます。励起準位の場合は `inputs: {assign: [["Ar@1s5", "018001.000002"]]}` のように既知の状態名と行IDを結びます。明示した行だけを取得し、候補外の状態でも参照資料として保存します。`rgen records RUN --target Ar@1s5 --quantity electronic_state_assignment --detail` で未審査の帰属、J、原行、照会先を確認できます。状態整合だけを許可した場合、準位エネルギーの資料を解析に導入しません。エネルギーに許可を追加すると、その判定が必要とする準位差を同じ原行から取得できます。

項の記号が全スピンを含む場合だけ、多重度 `2S+1` を結果に含めます。Ar(1s₅)のペア結合項はそのまま保存し、Jや縮退度から全スピンを補いません。分子の電子項でも明示されたスピンを利用できます。ASDの取得範囲は原子に限り、同位体未指定のHにはASDの¹H行を対応づけません。[NISTの結合様式と項記号](https://www.nist.gov/pml/atomic-spectroscopy-compendium-basic-ideas-notation-data-and-formulas/atomic-spectroscopy-2)

| 概要量 | 掲載集合で集計するもの |
|---|---|
| `lowest_excitation_energy_eV` | ground termからの正の最小励起。ground termの微細構造はこの概要から分けます。 |
| `no_lower_e1_candidate_energy_eV` | 厳密に低いエネルギーにパリティ・J条件を満たす下位候補がない準位の最小値。 |
| `ground_e1_candidate_energy_eV` | ground準位とのパリティ・J条件を満たす正の最小励起。 |

これらのE1条件は掲載集合と選択則の一部に基づきます。個別状態の帰属、行列要素・強度・寿命・衝突消光・人口には別の情報が必要です。[ASD準位と注記の説明](https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) · [ASDの遷移候補](https://physics.nist.gov/PhysRefData/ASD/Html/lineshelp.html)

```powershell
acquire asd Ar C+ --resolved-below 12 --out work/asd
acquire asd Ar --assign 'Ar@1s5' 018001.000002 --out work/ar-1s5
```

`--resolved-below` は、確定したJ・一意の準位名・同電荷の基底ゼロ・対応する電離限界を確認できた正の絶対準位のうち、指定上限以下かつ電離限界未満の準位を取り込みます。ASDの既定Hは¹Hを指すため、同位体未指定のHへの実準位の割当ては保留します。`--assign` ではLevels Formで行IDを表示して配位・項・Jを確かめ、既存の状態名と一行を対応づけます。両経路の個別 `excitation_energy_eV` 記録は参照基底を `related_state` に持ち、`imported` として保存されます。[ASD Levels Form](https://physics.nist.gov/PhysRefData/ASD/levels_form.html)

### ExoMolの分子準位

同一同位体・同一データセットの公式 `.def.json` と `.states` または `.states.bz2` を使います。閉殻二原子分子の `dcs` と、電子状態・角運動量成分が列定義にある二原子分子の `dos` が対応範囲です。RDKitで明示SMILESと定義の核種を照合します。`--rows` は元データセット内の準位IDです。

```powershell
acquire exomol 1H2__RACPPK.def.json 1H2__RACPPK.states.bz2 --ground 'H2@ground;structure=smiles:[1H][1H]' --ground-row 1 --rows 2 --out work/exomol
acquire exomol 16O2__SWYT.def.json 16O2__SWYT.states.bz2 --ground 'O2@ground;structure=smiles:[16O]=[16O]' --ground-row 1 --rows 10 104 116 --out work/o2-swyt
acquire exomol 14N-16O__XABC.def.json 14N-16O__XABC.states.bz2 --ground 'NO@ground;structure=smiles:[14N]=[16O]' --ground-row 1 --rows 32 172 332 --out work/no-xabc
```

参照行は `dcs` では一意な `E=0, v=0, J=0`、`dos` では全表で一意な `E=0, v=0` です。`dos` ではNOの `J=1/2` のような基底も使います。必要な電子項、振動、J、パリティ、結合方式に応じた追加量子数と、MARVEL・有効ハミルトニアン・計算等の由来を保存します。`gtot` は核スピン重みを含む元の縮退度です。読込みでは選択行、参照行、データセット版、ファイルのSHA-256と行数を保持します。`dos` の行数不一致や同じ量子数の競合は取込みエラーです。

状態別反応の下位端点に基底を使う場合は、recordの `related_state` にある完備な基底IDを指定します。元の `--ground` は `source_declaration.ground.requested_state` へ保存されます。振動・回転・電子の単一軸を分け、複数軸が変わる場合や軸が確定しない場合は `rovibronic` とします。純粋な緩和過程への適用は両端の量子数から別途判定します。出力は未審査の参照記録です。[緩和過程の判定](reaction_judgment_matrix.md) · [ExoMolの量子数](https://www.exomol.com/data/quantum-cases/) · [¹H₂ RACPPK](https://exomol.com/data/data-types/linelist/H2/1H2/RACPPK/) · [¹⁶O₂ SWYT](https://www.exomol.com/data/molecules/O2/16O2/SWYT/) · [¹⁴N¹⁶O XABC](https://www.exomol.com/data/molecules/NO/14N-16O/XABC/)

### ローカルデータベースとCCCBDB

`acquire atoms ELEMENT --out WORK` は任意依存のmendeleevから原子の物性を取得します。取得した各値は `snapshot.yaml`、要求ごとの取得成否は `attempts.yaml` で確認します。電子束縛の判定で使う量と不確かさ、付着の安定化や速度は個別に確認します。

`acquire chemicals SPECIES.yaml --out WORK` は輸送物性と熱化学を同じ対象同定から取得します。設定実行では要求量に対応する表を照会し、方法・単位・参照条件は量ごとに保持します。取得元の化学式を照合し、例えばCFをCH₃Fの別名として扱いません。形成量などでは選んだHfg/S0gの表名、パッケージ版、CAS、量の原IDを保持します。出典で確認したATCT_G/CRCの参照温度は298.15 Kです。未知の標準圧や電子規約は未確認として残します。

`acquire cccbdb SPECIES.yaml --page PAGE.html --out WORK` は中性気相基底対象の分極率を、対応するローカルHTMLから取得します。明示照会で取得する場合は `--page` を省略できます。元の物性資料・方法は確認できる範囲で記録します。[取得先台帳](../src/acquire/source_catalog.yaml)

## 保存済み結果との照合

状態については組成・電荷・相・構造・内部状態、反応については両辺の状態と量論係数・過程・第三体・安定化・対象チャネルを確認します。たとえば複数の反応が同じ式を持ち、元資料から過程が分からなければ保留します。保存済みの `reaction_id` を使う場合も、基準結果から対応する物理対象を確認します。[記録の対象と反応](registry_data_guide.md#対象と反応)

```powershell
rgen ingest SNAPSHOT.yaml --result RESULT --out work/case-review
```

`overlay.yaml` が照合済み記録、`review_queue.yaml` が保留した原宣言・理由（`review`）と原入力ごとの最新対応先（`matches`）です。案件には複数のsnapshotを順次照合できます。基準結果が更新された場合は同じ原宣言を再照合でき、値や同定を書き換えた資料は別宣言として扱います。案件を移すときは数表等の相対参照も保ちます。処理が完了しても未照合の資料や未審査の量が残り得ます。断面積・速度係数の後段の照合を先の物理判定に自動で戻すことはありません。[保存結果からの引渡し](output_reference.md#反応セットと科学量の引渡し)

### Registryへの明示保存

`adopt` には照合済みのoverlayまたは物理対象を同定できるsnapshotと、存在するRegistryディレクトリを渡します。空のRegistryも使えます。まず書込み予定を確かめます。

```powershell
rgen adopt work/case-review/overlay.yaml --registry DIRECTORY --dry-run
```

`--dry-run` を外すと原本・数表と対応する科学記録を保存します。対象に配置できなかった宣言は `unplaced`、形式不正や同一IDに対する科学内容の競合は入力エラーです。新規の状態・反応では参照専用の容器を作り、元記録の候補範囲と審査資格を保ちます。設定実行の `data.persist` は必要なら新しい保存先を作り、同じ保存処理を使います。

照合案件とRegistry更新ではそれぞれ同時書込みを制限し、通常のI/O失敗時には復旧を試みます。Registry公開前にコピーした原本のSHA-256を検証します。プロセス中断、外部からの直接編集、同時読込み中の一貫性はこの保証の対象外です。[Registry保存処理](../src/reactgen/adopt.py)

## 派生量の作成

`rgen derive --registry DIRECTORY --out derived.yaml` は、入力Registryで条件が揃う対象の質量と、個別準位の0 K形成エンタルピーをoverlayへ出力します。質量には親の値または組成と各原子の値を、形成量には基底の0 K値と対応する準位差を用います。組成和で省いた結合の質量欠損や、励起種で無視した質量差 `E/c²`、原子量と明示核種質量の区別は派生記録に残ります。イオン質量の近似と衝突座標変換は同じCODATA 2022電子質量を使います。[形成エンタルピーの参照](registry_data_guide.md#形成エンタルピーの参照)・[CODATA 2022の定数表](https://doi.org/10.1103/RevModPhys.97.025002)

出力先は検証済みのファイルで置き換えます。元資料と併用する場合は両方を `data.initial` または `--evidence` で指定します。有限温度の熱補正を求める操作は[独立した気相計算](computation_design.md)で説明します。
