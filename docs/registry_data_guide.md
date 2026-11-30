# 科学記録の入力形式

状態や反応に資料を追加するときは、対象を表す情報、原資料が主張する内容、指定条件で数値を使う資格を分けて記入します。Registry、snapshot、overlayで同じ科学記録を表現できます。ガス、供給粒子、運転条件を指定するCaseと、解析後の正規結果には別の形式があります。[通常利用](../README.md) · [公開出力仕様](output_reference.md)

| 入力 | 使う場面 | 主な格納先 |
|---|---|---|
| Registry | ひとまとまりのローカル資料を継続して使う | `registry/species/*.yaml`、`registry/reactions/<group>/*.yaml`、`registry/materials/*.yaml`、`registry/assets/` |
| snapshot | 原資料や計算から作った独立記録を渡す | `snapshot_version: 3`、`kind`、`records` |
| overlay | 照合済み記録や派生値を対象ごとに持つ | `state_records`、`reaction_records`、`datasets` |

この文書は記入事項と評価に必要な情報の正本です。取得・照合・保存の操作は[データ取得・照合・保存](data_sources.md)、収録資料の出典と配布条件は[出典・配布方針](source_license_policy.md)を参照してください。

## 対象と反応

状態を特定するときは、組成と電荷に加え、相、構造、内部状態を資料に合わせます。反応では各参加状態と係数、変換の過程、粒子の役割を示します。検索名や原資料の行IDは出典として保持します。RegistryのローカルIDを使う場合も、種の明示した組成や状態などから解析上の対象が決まります。

| 欄 | 記入する内容 |
|---|---|
| `species`、`composition`、`charge` | 化学式または状態IDで対象を指します。明示する組成と電荷をIDと揃えます。 |
| `phase`、`structure` | 相と構造です。一般snapshotで相の宣言がなければ `unknown` になります。SMILES以外の資料内識別子には、通用する出典と同定根拠を付けます。 |
| `state.kind`、`label`、`scope`、`lifetime_class` | 内部自由度、帰属、`level/term/group/hypothesis` の範囲、群・仮説の寿命制約です。具体準位の寿命は属性です。回転準位の例は `H2@J1;kind=rotational;scope=level` です。 |
| `identity_scope` | `state` は宣言した物理対象、`composition` は構造・内部帰属を同定していない組成仮説です。組成仮説は `kind: unspecified` と `scope: hypothesis` を使います。 |
| `records[].members` | 集約状態の原資料で確認できる構成準位です。出典が積算範囲で定義する場合は、その範囲を原宣言に記録します。 |
| `reaction`、`family`、`type` | 反応式、衝突区分、過程です。式は `A + B -> C + D`、係数は `2 e` のように指定します。 |
| `third_body`、`surface`、`stabilization` | 第三体、材料、安定化の宣言です。過程やこれらの条件で区別すべき反応は個別に記録します。 |
| `channel_scope` | `product_resolved` は生成物を特定したチャネル、`total/total_process` は合計、`unknown` は範囲未確認、`energy_relation` はエネルギーの関係量です。 |
| `transformation` | 組成・電荷・準位や明示グラフの変換を示します。保存時の表現は公開出力仕様を参照してください。 |

`N2` は `N2@ground`、`H+` は `H+@ground`、`Ar*` は励起先を特定しない `Ar@electronic` になります。同梱の4s集約種は `Ar@4s;scope=group` です。`ground` で記入した対象の異性体や振動・回転量子数には、原資料が示す範囲を適用します。相や構造は `N2@ground;phase=solid`、`C2H6O@ground;structure=...` のように状態IDでも指定できます。snapshotとoverlayではIDと明示欄を照合し、例えば `;phase=gas` と `phase: solid` の矛盾は入力エラーです。

衝突区分には `electron/ion/neutral/surface`、過程には `charge_exchange`、`collisional_detachment`、`mutual_neutralization` 等の現行名を使います。外部資料の語彙を対応づけた場合は原文を `source_declaration` に置きます。格納ディレクトリ名は物理分類や反応物の根拠と区別します。[反応の対応範囲](reaction_judgment_matrix.md) · [反応の保存項目](output_reference.md#正規結果)

`candidate_scope` は、その宣言を候補定義として使うかを決めます。各科学記録の既定値は `reference_only` で、探索候補として新規に導入する場合は `nominate` を明示します。Registryの状態・チャネル容器は既定で候補を定義します。状態容器では、候補定義だけなら `records` が空でも記入できます。容器の候補範囲、各科学記録の候補範囲、科学的な資格は独立しています。[候補生成と証拠](core_design.md#入力候補証拠)

## 状態と物性

Registryの種には対象を記入し、その対象の存在、物性、熱力学モデルは `records` で出典ごとに分けます。例えば、状態の存在を述べる資料と質量を与える資料を次のように区別します。下記は合成の形式例です。

```yaml
id: Ar
composition: {Ar: 1}
charge: 0
phase: gas
state:
  kind: ground
records:
- record_id: identity_record
  source: {provider: local_example, collection: state_identity, citation: "状態同定の出典"}
  existence: confirmed
  existence_source: "当該状態を同定した記録"
  status: imported
- record_id: mass_record
  source: {provider: local_example, collection: atomic_properties, release: "1", citation: "質量の出典"}
  status: imported
  properties:
    mass_amu: {value: 39.948, unit: amu, method: evaluated, tier: imported}
```

`existence` の語彙は `confirmed/unknown/hypothetical` です。出典の存在主張は、その主張を記した `existence_source` と資格を使って評価します。電子束縛は電子親和力等の値と `qualifier`、寿命は `lifetime_s` を用いる独立の情報です。物性・NASAの資格は各値やモデルに置き、未宣言のtierは `imported` です。

各Propertyは値、単位、定義や参照条件を持つマッピングです。欠測は `mass_amu: {value: null, unit: amu}` のように記録内で示します。`mass_amu: 40` や `mass_amu: null` のような項目自体の不正型は、値の不足とは異なる入力エラーです。

### 集約状態と構造の対応

集約状態の `members` には、その出典が特定した準位を記入します。全構成員の確認と審査が済んだときは、同じ状態記録に `review_scope: [state_membership_complete]` を指定します。部分列挙は既知の所属を述べるために使います。完全定義がある場合はその範囲が基準となり、審査済みの完全定義同士が競合する場合は、一つの群としての範囲計算を確定できません。[励起状態と集約の設計原則](core_design.md#励起状態と集約の設計原則)

化学式IDで管理するRegistry種へ、確認済みの結合グラフを対応づける場合は、種の `molecular_identity` に `smiles` と出典の書誌情報・URLを記入します。組成、電荷、相、準位、核種を含むグラフが一致し、気相存在と構造に必要な審査根拠があるときに、構造付きの代表IDへ対応づけます。内部準位の対応には、同じ構造の基底参照も必要です。

独立の `records` 要素には、その出典が対象とする構造を `molecular_identity` に置きます。構造固有の値、特定異性体のCAS、明示核種の質量はそれぞれの対象と出典の範囲で使います。構造の審査には `structure_identity` を指定し、探索に導入する場合は候補範囲も明示します。[状態の同定と物性の適用](core_design.md#状態の同定と物性の適用)

### overlayに置く状態記録

overlayでは正規対象IDをキーにし、下にRegistryと同形式の記録を並べます。照合したsnapshotはこの形式で保存できます。

```yaml
state_records:
  Ar@ground:
  - record_id: mass_record
    phase: gas
    source: {provider: local_example, collection: atomic_properties, release: "1"}
    properties:
      mass_amu: {value: 39.948, unit: amu, method: evaluated, tier: imported}
```

### 出典と資格

出典の正規情報は `provenance` に入り、`source` の明示識別子もここへ正規化します。provider、collection、release、原資料の `record_id`、citation、URLなどを確認できる範囲で与えます。`source_declaration` は原宣言・元単位・注記と取得来歴を保持します。`method` の `measured/evaluated/calculated/estimated/unknown` は方法の区別です。

`status` は宣言の扱い、`tier` は値の資格に関わる区分、`review_scope` は審査した主張を表します。審査範囲が空の場合、各主張は未審査です。`rejected/conflicting` の親科学記録はその宣言全体を利用対象から外します。例えば、存在主張の保留と利用可能な独立物性を分ける場合は個別に記録します。

| 記録 | `review_scope` に書く対象 |
|---|---|
| 状態の存在 | `state_existence` |
| 明示構造の同定 | `structure_identity` |
| 群の構成員の網羅性 | `state_membership_complete` |
| 個別物性 | `ionization_energy_eV`、`electron_affinity_eV`、`enthalpy_formation_eV` などの物性名 |
| NASAモデル | `thermochemical_model` |
| 反応の根拠・エネルギー | `channel_assertion`、`threshold_eV`、`delta_e_eV` などの量名 |
| 数値dataset | その `kind` |

ローカル参照はsnapshot・overlayでは各ファイルの親、RegistryではRegistryルートを基準にします。個別計算の `calculation_assets` は、入力・報告・ログごとに `path` と `sha256` を持ちます。照合と保存で検証した原本は `assets/calculations/` に置き、元のファイル名は `original_path`、計算の宣言は `source_declaration` で辿れます。欠損・改変は照合で保留、採用で書込みエラーとなり、通常解析では依存する記録の利用理由へ反映します。[独立計算の入力と原本](computation_design.md)

取得時の `file`、SHA-256、URL、時刻だけを持つ上流メタデータは元資料の履歴です。`input_name`、`raw_path`、`original_raw_path`、`manifest_asset` のあるローカル参照では、`raw_path` とSHA-256が必要です。原本とmanifestを照合して移送し、`manifest_asset` と `source_manifest` を併記した場合は両者の内容も確認します。[取得時の原本とmanifest](data_sources.md#ファイル取得とローカル変換)

### 形成エンタルピーの参照

Propertyの `formation_reference` に参照条件を書きます。次は形式を示す合成値です。

```yaml
enthalpy_formation_eV:
  value: 1.0
  unit: eV
  tier: imported
  formation_reference:
    temperature_K: 298.15
    basis: standard_elements
    standard_pressure_Pa: 100000.0
    electron_convention: electron
```

温度は有限で0 K以上、標準圧は有限で正です。`basis: standard_elements` は明示温度・標準圧における元素の標準参照状態を基準とします。参照に未確認の欄があっても宣言は保持できます。反応熱には正味寄与する全種で共通の温度・元素基準・標準圧が必要です。気相の0 K値だけを使う場合は、全資料で標準圧が未宣言の組も扱い、その参照圧は出力でも未宣言です。点値として未解釈の上限・下限等の `qualifier` は原宣言に残ります。

電子規約は `ion` または `electron` です。中性形成量の比較は電子規約に依存せず、0 Kでは両規約が一致します。有限温度のイオンを比較するときは明示規約を揃えます。`electron` 規約の電子形成量は0です。`ion` 規約で自由電子の正味量論係数が非ゼロなら、共通参照での非負の `electron_enthalpy_eV` を明示します。適格な形成量の競合は、電子項の不足だけで解消しません。参照条件不足はそれに依存する反応熱へ作用します。[保存される熱化学値](output_reference.md#熱化学値と出典) · [NISTの電子熱化学規約](https://webbook.nist.gov/chemistry/ion/)

外部資料の有限温度値を0 Kへ換算して記録する場合は、共通条件での熱増分を別途揃えます。`h_s(T) = H_s(T) − H_s(0)` として、同じ基準の反応熱は `ΔrH(0) = ΔrH(T) − Σν_s h_s(T)` です。量論係数 `ν_s` は生成物を正とします。中性種の形成量を換算する場合は `ΔfH_s(0) = ΔfH_s(T) − h_s(T) + Σ_a n_sa h_element,a(T)` です。`n_sa` は種 `s` に含まれる元素 `a` の原子数で、`h_element,a` は元素の標準参照状態の熱増分を元素原子1 molあたりに揃えた値です。ここでは形成量と `h_s` を種1 molあたりで揃えます。イオンでは電子規約と必要な熱項を別に確認します。資料から手作業で換算する場合の式です。現行の形成量評価は入力された共通参照を使います。[熱関数の参照例](https://janaf.nist.gov/tables/H-083.html) · [NISTの気相イオン熱化学](https://webbook.nist.gov/chemistry/ion/)

## 量ごとに必要な情報

次の情報は、それぞれの量を科学的に利用する場合に確認します。欠測や未確認条件をレビューのために保留して保存できます。

| 量・表現 | 必要な対応 |
|---|---|
| `ionization_energy_eV`、`electron_affinity_eV` | 対象、エネルギー単位、資格、`definition: atomic/adiabatic/vertical`。関係先を明示する場合は対応する正イオン／負イオンの基底状態です。 |
| `excitation_energy_eV` | 準位または集団、値、単位、資格、参照基底との対応です。集団の代表値は集団の量として扱います。 |
| `enthalpy_formation_eV` | 共通の参照温度・元素基準・標準圧と、量に応じた電子規約です。 |
| `proton_affinity_eV`、`gas_basicity_eV` | `related_state` で共役酸、`formation_reference.temperature_K` で温度を示します。GBには共通の明示標準圧も必要です。 |
| `mass_amu` | 対象、正の質量、`u/amu/Da`、資格です。lab→COM換算は実際の参加粒子を使います。 |
| `thermochemical_model` | NASA7のlow/high各7係数、境界温度、相、標準圧、資格です。 |
| `rate_coefficient` | 値または式・表、単位、次数、測定量、チャネル範囲、温度等の適用条件、資格です。 |
| `energy_transfer_coefficient` | 状態を指定した二体チャネル、エネルギー×体積/時間、次数2、交換の向き・定義・条件・資格です。 |
| `cross_section` | 衝突エネルギーの軸と単位、曲線等の表現、測定量、チャネル範囲、適用条件、資格です。 |
| `sticking_coefficient` | 材料・入射粒子、`sticking_probability`、無次元値または曲線、表面条件、資格です。 |
| `threshold_eV`、`delta_e_eV` | `energy_properties` の値・単位、定義、資格、必要な参照条件です。 |

NASA7の境界は正の有限温度で `t_min < t_mid < t_max` を使います。low/highの係数が同一の単一区間は端点の `t_mid` でも受理されます。係数と範囲・相・標準圧を記録し、対応する定義と資格を確認します。同じ物理条件の同じ係数を述べた別出典は両方保持します。[熱力学原本の導入](data_sources.md#熱力学原本の導入)

### エネルギー移行係数と条件

`kind: energy_transfer_coefficient` の `observable` は下表の定義を使います。要求で選択する場合の `definition` は同じ名前です。正規単位は `eV*m3/s` です。

| 定義 | 意味と必要な条件 |
|---|---|
| `internal_to_translational_energy_transfer` | 正は粒子の内部エネルギーから全並進へ、負は逆向きです。状態別の振動・回転遷移の全移行を表します。 |
| `projectile_to_target_translational_energy_transfer` | 正は第1人口から第2人口へ、負は逆向きです。ビームでは入射エネルギー軸と `validity.unresolved_conditions` の `projectile_state/target_state/energy_frame/target_at_rest: true` を使います。熱的資料では主軸 `projectile_temperature`（K）、固定条件 `target_temperature_K`、両役割、`distribution_model: two_maxwellians_common_bulk_velocity` を使います。 |

熱的二人口はCaseにも `projectile_temperature_K/target_temperature_K/distribution_model` と役割を明示します。係数は二人口の密度積あたりのエネルギー移行を表します。共通平均流速・等温の弾性平衡ではゼロ、静止標的へのビーム移行は非負です。`J*m3/s`、`eV*cm3/s` などは対応する次元で換算します。[利用するモデルと限界](reaction_judgment_matrix.md)

通常の数値主軸は `gas_temperature/electron_temperature/ion_temperature/surface_temperature`、`electron_energy/collision_energy/ion_energy`、`reduced_field` です。該当量では二人口の `projectile_temperature/target_temperature` も扱います。正規単位はそれぞれK、eV、Tdです。Propertyのエネルギー単位の例は `eV`、`J`、`J/mol`、`kJ/mol`、`kcal/mol` です。`kcal/mol` は熱化学カロリーで換算します。[NISTの換算定義](https://www.nist.gov/pml/special-publication-811/nist-guide-si-footnotes)

## 反応とdataset

反応の主張は独立した `records`、数値係数は `data.datasets` へ記入します。次は分離を示す合成例です。

```yaml
pair: {family: ion, projectile: Ar+, target: O2}
channels:
- id: Arp_O2_charge_transfer
  type: charge_exchange
  reactants: [{species: Ar+}, {species: O2}]
  products: [{species: Ar}, {species: O2+}]
  records:
  - id: local_example_channel
    reaction: "Ar+ + O2 -> Ar + O2+"
    type: charge_exchange
    status: imported
    source: {provider: local_example, collection: channels, record_id: channel_row}
  data:
    datasets:
    - id: example_rate
      kind: rate_coefficient
      form: constant
      unit: m3/s
      independent_variable: gas_temperature
      observable: reaction_rate
      channel_scope: product_resolved
      reaction_order: 2
      parameters: {value: 1.0e-15}
      validity: {quantity: gas_temperature, minimum: 298, maximum: 298, unit: K}
      status: imported
      method: measured
      source: {provider: local_example, collection: rates, record_id: rate_row}
```

同じpairの別ファイルにあるチャネルも読み込みます。Registryのchannel IDは全体で一意とし、同じ物理反応への別出典は、そのchannelの独立記録として追加します。

`kind` は物理量、`form` は値の表現です。`constant` は `parameters.value`、`arrhenius` は `A/b/Ea` と活性化エネルギーの単位 `parameter_units.Ea` を記入し、`reference_temperature_K` に基準を置きます。速度式は `k=A(T/Tref)^b exp(−Ea/(kB T))` です。`table` は2列の参照asset、軸の量、`parameter_units.x` または対応する `validity` の単位を示します。`reference_only` は出典への参照です。速度係数には一次 `s-1`、二次 `m3/s`、三次 `m6/s`、断面積には `m2`、確率には `1` を推奨します。

`validity` は `quantity/minimum/maximum/unit` で既知の範囲を指定し、別の適用条件は `unresolved_conditions` に保持します。条件に対応する評価処理がないときは必要作業を返します。数値表は参照assetの実測ハッシュと宣言ハッシュを区別し、評価に使うバイト列を照合します。正常に読める数表の資格と適用性は、単位、軸、observable、次数、条件、審査範囲から評価します。数値datasetの審査範囲は対応する `kind` です。[判定と数値利用](output_reference.md#判定と数値利用)

overlayでは対象反応IDをキーに、科学的な主張を `reaction_records`、数値を `datasets` へ置きます。snapshotでは独立した反応記録に `reaction` と `type`、必要なfamily・第三体・材料・安定化と出典を記入します。数値がある場合は同じ原記録に `kind/form/unit/parameters/validity` 等を宣言できます。snapshotの各要素や独立 `records` 内の入れ子の `datasets` は形式エラーです。

断面積の観測量には、例えば運動量移行と反応イベントの区別があります。合計の測定結果はその範囲で保存します。保存した断面積曲線や付着確率を利用できることと、分布平均・入射流束などを使った係数変換は個別に判断します。値の選び方は[数値の採用要求](output_reference.md#数値の採用要求)を参照してください。

## 科学記録の同一性

成果物の参照に使う状態ID・反応ID、Registryの容器ID、出典のID、独立した科学記録の正規IDを分けます。snapshotから読んだ原IDは、provider・collection・release・source_idなどが示す出典の文脈を含めて正規化します。元のIDがなければ科学内容と出典から内容IDを作ります。出典内の同じ行番号は版を付けて区別します。

状態snapshotでは原 `record_id` または `source.record_id` から `source-state`、原IDがなければ `local-state` のIDを生成します。保存済みのoverlay・Registryの `record_id` は正規IDです。反応snapshotでは原 `record_id` がある場合は `source-reaction`、原IDがなければ `local-reaction`、明示 `id` からは `reaction-record` のIDを生成します。数値datasetの明示 `id` は正規ID、`source.record_id` や数値snapshotの `record_id` は出典内のIDです。

再取得で時刻や保存先だけが違う場合、科学内容の競合とは扱いません。取得宣言が異なる記録を併記し、完全な再入力は重複追加しません。値、注記、物理条件、資格の違いは保持し、同IDの科学内容の変更は照合で保留、採用で入力エラーにします。数値の比較には次元の合う既知単位の換算を使い、絶対不確かさも対応する単位と原宣言を保ちます。各量の競合は同定済みの対象や独立した主張まで消しません。

## 科学量の定義と反応エネルギー

Propertyは `definition` で量を定義し、`related_state` で関連する状態を指定できます。分子の基底状態差に使うIE・EAは断熱値が必要です。EAは電子束縛で放出されるエネルギーを正とし、負イオンの基底状態差には対象へ適用できる正のEAを使います。プロトン移動 `AH+ + B → A + BH+` の記録には、同温度の `PA(A)−PA(B)` に対応するΔH、同温度・同標準圧の `GB(A)−GB(B)` に対応するΔG°を区別して使います。[NISTの量定義](https://webbook.nist.gov/chemistry/ion/)

`energy_properties` の独立したPropertyに、値・単位、定義、資格、参照、出典、不確かさを置きます。`threshold_eV` は `channel_threshold/appearance_energy`、`delta_e_eV` は `products_minus_reactants` などで意味を明示します。断面積曲線との閾値照合では、曲線の `validity.unresolved_conditions.energy_frame` と、閾値の `source_declaration.energy_frame` を比較します。重心系は `com`、静止標的への入射は `target` または `lab` です。異種重粒子の実験室系同士は入射粒子も合わせます。異種対で座標系を揃えられない場合は、曲線を保持して閾値の比較を保留します。[保存される量の定義](output_reference.md#量の定義と独立した反応エネルギー) · [IAEA CollisionDBの座標系](https://doi.org/10.1088/1741-4326/acf5da)

指定した親状態から指定フラグメント状態へのD₀のように、エネルギーの関係だけを記録する場合は `channel_scope: energy_relation` とします。次は値と出典を確認する前の記入例です。

```yaml
snapshot_version: 3
kind: reaction_record
records:
- reaction: F2@ground;phase=gas -> 2 F@ground;phase=gas
  family: neutral
  type: dissociation
  channel_scope: energy_relation
  status: imported
  energy_properties:
    delta_e_eV:
      value: null
      unit: eV
      definition: products_minus_reactants
      formation_reference: {temperature_K: 0}
      status: imported
```

標準反応量と指定経路の障壁も参照専用の関係量です。各Propertyの `reaction_conditions` に、標準反応量は `temperature_K/standard_pressure_Pa`、障壁は `path_id/direction` を指定します。相・状態・向き・量論を照合し、別条件の量や別経路は独立した記録にします。逆向きの資料を使う場合の符号係数と実際に採用した入力は結果で確認できます。[独立計算の適用範囲](computation_design.md) · [計算と経路](output_reference.md#計算と経路)

## snapshotの入力例

WebBookの評価IEを未審査の記録として保持する例です。原資料の値と、解析で採用するための状態・定義・資格はそれぞれ確認します。[N₂の原資料](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379&Mask=2024)

```yaml
snapshot_version: 3
kind: state_property
source:
  provider: nist_webbook
  collection: SRD69
  citation: NIST Chemistry WebBook, SRD 69
  url: https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379&Mask=2024
records:
- species: N2
  phase: gas
  property: ionization_energy_eV
  value: 15.581
  unit: eV
  uncertainty: {absolute: 0.008, unit: eV}
  method: evaluated
  status: imported
```

`snapshot_version: 3` と空でない `kind`、記録マッピングの `records` 配列を指定します。共通 `source` はマッピングで、未指定またはnullは共通出典の指定なしです。数値の個別 `kind` を指定でき、未指定ならsnapshotの `kind` が使われます。異種の量を混在させる場合は各数値記録で量名を明示します。

先頭の `candidate_scope: reference_only` は全記録を参照専用にします。候補定義と参照記録を混在させる場合は、先頭で参照専用に固定せず、対応する要素ごとに候補範囲を指定します。別出典は配列の別要素に記載するか、別ファイルのまま `--evidence` へ指定できます。

## 更新操作

Registryの種・反応・材料は現行の欄構成を使います。Registry容器の入力は、保存結果の `schema_version` とは独立しています。反応容器では `channels[].reactants` にすべての量論項を記入し、`pair` を参加粒子と揃えます。一粒子反応では `pair.target` を省略します。

照合結果のoverlayまたは物理対象の明示されたsnapshotを保存できます。同定済みの新規状態・反応を保存する場合は参照専用の容器が作られます。各独立記録には、原宣言にある候補範囲と資格が引き継がれます。外部名や過程の照合が必要な場合は、先に保存結果との照合を行います。[照合・永続保存の操作と保留](data_sources.md#同定と存在根拠) · [派生量の作成](data_sources.md#派生量の作成)
