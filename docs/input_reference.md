# 公開仕様　入力設定

設定する対象は、供給と物理条件、探索する反応、各判定で使う資料と計算、受領時に必要な反応と量です。次の順で決めると、入力した条件がどの結論に作用するかを追えます。

| 決めたいこと | 設定の正本 |
|---|---|
| 反応を生成するか、特定の量だけを得るか | [入力の全体像と公開入口](#設定実行と必要量の照会) |
| 運転条件・入射条件・熱化学の参照点をどこに置くか | [物理条件の記入先](#物理条件の記入先) |
| 何をどの順で判定し、どのDB・計算を使うか | [判定レイヤー別の入力](#判定レイヤー別の入力)・[状態の入力と補完](#状態の入力と補完)・[熱力学・エネルギーの判定方法](#熱力学エネルギーの判定方法) |
| 同じ対象の資料と計算値をどう選ぶか | [数値の採用要求](#数値の採用要求) |
| 全反応・特定の枝・独立した状態のどれに何を要求するか | [必須量を課す範囲](#必須量を課す範囲) |

結果の配置、判定・量の読み方、終了コードと受領形式は[保存結果・照会・引渡し](output_reference.md)にあります。

## 設定実行と必要量の照会

供給と物理条件、モデルに渡したい量を一つのYAMLに記入します。反応探索は `case` と `exploration`、独立した状態量は `delivery.quantities.targets` から始めます。入力設定と解析後の `result.yaml` 内の `input` はそれぞれ異なる形式です。配布例は基底Arと電子を供給し、弾性散乱の端点差を要求しています。[配布例のYAML](../cases/elastic/config.yaml)

| 入力欄 | 利用者が決めること | 省略時の動作・記入が必要な場面 |
|---|---|---|
| `case` | `gases` は中性基底ガス、`supplies` は電子・イオン・励起状態などの供給粒子。構造、表面、運転条件、熱化学参照点もここに置く。 | ガスと供給のいずれかから探索を開始できる。`explicit_reactions` は候補を式で追加する場合にだけ記入する。状態の量だけを要求する場合は供給を省ける。 |
| `exploration` | `families / processes` で候補の範囲、`limits` で探索上限を指定。 | 区分・過程を省くとその項目で絞らず、空リストでは探索を閉じる。既定の深さは3。`max_atoms` は自動生成する生成物1粒子の原子数上限で、省略時は供給の最大原子数の2倍（最低2）。 |
| `assessments` | 実行する判定と順序。熱力学・固有エネルギーの `methods` は、量ごとに資料、計算、判定に使う方法を指定。 | 既定は `state → thermochemistry → energy → reaction_evidence`。`configure` で既定段を設定し、`append` で任意段を追加する。段を省く・並べ替える場合は実行する段だけを順に列挙する。保存則と式整合は常時検査する。 |
| `data` | `initial` は読み込むローカル資料、`operations` は取得・計算の定義、`selection` は科学記録の採用規則、`persist` は得た資料の再利用向け保存先。 | 内部Registryも使うときにパスを明示する。省略時は外部初期資料0件、外部取得なし。`source` は取得先、`providers` は資料上の出典。一般の不足補完は操作の `for`、特定の判定方法からの取得は `reference.acquire` で同じ操作を指定できる。 |
| `calculations` | `states` に状態ごとの計算入力を一度定義し、操作ごとの `inputs / resources` に共有するモデルや資源を書く。 | 計算を実行する箇所は段内の `calculation` または `data.operations` で指定する。一か所だけで使う設定はその操作に直接書ける。反応別の差分は対象を指定した段内規則に置く。 |
| `delivery` | 採用条件（`family / process / verdicts / level_resolution`）と、引渡しに必要な量（`quantities`）。 | 省略時は基本採否と到達性で反応を選ぶ。各反応に必要な量は `per_reaction`、特定の状態や有向反応に必要な量は `targets` に書く。ΔH°・ΔG°を整合した一組で渡す指定は `standard_thermochemistry_pair`。 |
| `output` | `directory` で実行結果の保存先、`views` で追加するHTML・単体図・DNTを指定。例えば `output: {views: [{kind: report}]}` でHTMLを生成する。[表示範囲と絞り込み](output_reference.md#対象範囲と選択)・[単体図とHTML](output_reference.md#単体図とオフラインhtml) | 既定は設定ファイル基準の `result/`。図を省いても正規結果、反応・判定のCSV、衝突区分別の表、納品反応表を保存する。 |

`case: {gases: [Ar], supplies: [e]}` でArと電子から探索を始められます。`case: physical.yaml` と書く場合は、別ファイルの直下に `gases` などの物理入力を書きます。相対パスで指定した `case`、`data.initial`、`data.persist`、`output.directory` は、この設定ファイルのある場所を基準にします。初期資料のない実行で外部DBを利用するには取得操作が必要です。資料を継続利用する際は、保存先と次回に読み込む資料をそれぞれ明示します。[資料の取得・保存](data_sources.md#操作の選び方)

実行前に `rgen check --config FILE --show-assessments --show-sources` で展開した判定順・命題、計算条件、初期資料にある出典を確認できます。供給と上限、明示式と探索範囲、入射条件と対象粒子、手元の入力パス、表示条件の命題名・量名など、入力から決まる矛盾はこの時点で検出します。正常は終了コード0、設定エラーは2です。資料の適格性・外部DBの応答・計算の成否・出力の書込みは実行して確かめます。Registryそのものを検査する入口は `rgen check --registry DIR` です。

`rgen analyze --input FILE --out DIR` が使うのは物理対象、探索、判定、手元の初期資料と採用方針です。設定された取得・計算操作はエラーになります。`delivery`・`output`・`data.persist` はこの入口で使用・検査せず、結果はCLIの `--out` に保存します。状態段だけの点検にはこの入口を使えます。通常納品の条件まで調べるときは同じYAMLを `check --config` に渡します。

`--show-sources` の `data.source_inventory.initial_providers` は初期資料に含まれた出典、`unobserved_provider_filters` は未観測の指定です。独自出典名も使えます。その出典の値を採用できるかは、対象・定義・条件の照合で決まります。

### 物理条件の記入先

| 知りたいこと | 公開YAMLの欄 | 記入例 |
|---|---|---|
| 系の運転条件 | `case.environment` | `gas_temperature_K: 300`、`electron_temperature_eV: 2`。電子温度はプラズマの運転条件です。 |
| 標準熱化学量の参照点 | `case.thermochemical_reference` | `{temperature_K: 500, standard_pressure_Pa: 100000}`。熱化学温度を省略した場合は、明示されたガス温度を使用できます。 |
| 入射エネルギー・相対運動の比較 | `assessments` または `assessments.append` 内の `layer: collision` | `single: {projectile_state: e, target_state: Ar, electron_energy_eV: 40, target_at_rest: true}` は静止したArへの電子の実験室系入射エネルギー。複数対は `pairs`、熱分布は `thermal` とし、一つの段にいずれか一種類を指定します。 |
| 個別の量を使う点・参照 | `delivery.quantities.targets.<名前>.conditions` または `.reference` | 個々の要求に、その量が使用する条件だけを指定します。同一要求に `conditions.gas_temperature_K` と `reference.temperature_K`、または `conditions.thermochemistry_standard_pressure_Pa` と `reference.standard_pressure_Pa` を重ねる場合は値を一致させます。 |

保存結果の `input.conditions` は解析で使用した条件をまとめた欄です。設定ファイルには上表の目的別の欄を使用します。[入射条件の定義](output_reference.md#衝突条件と保存する量)・[熱化学の参照と重複指定](output_reference.md#完全要求と納品の保存)

`collision.thermal.distribution_model` の対応値は `two_maxwellians_common_bulk_velocity` です。未知名は設定エラーになります。熱分布は指定した対の分布平均を必要とする量に使います。単一入射点の比較を行う場合は `single` または `pairs` に対象と条件を指定します。[入射条件と座標系](output_reference.md#衝突条件と保存する量)・[熱分布を用いるエネルギー移行係数](output_reference.md#エネルギー移行係数)

### 判定レイヤー別の入力

`assessments` には、評価する反応集合に適用する選択段を記入します。順序付きリストでは記入した段だけをその順に実行します。既定の段に差分を加えるときは `configure` で内容を設定し、`append` で任意段を末尾に加えます。反応を納品する `run` は `state` と `energy` を必要とします。独立した状態量だけを要求する場合や、明示反応を含まず探索を空にした場合は、必要な段を選べます。状態整合だけで反応候補を点検する場合は `analyze` を使います。

![供給と候補生成の下に判定レイヤーを既定の順に並べ、各レイヤーの左に読む資料・外部DB、右に値を補えるPsi4の計算、下に選定と引渡しを示した全体像](figures/00_overview/00_overview.svg)

図の中央が判定レイヤーで、点線の3段が `append` で加える任意段です。左のタグは各段が読む資料で、実線の枠は `data.initial` で読む手元の記録、破線の枠は `data.operations` で指定したときだけ照会するオンラインDB・ライブラリです。右は値を補えるPsi4の計算で、熱力学・固有エネルギー段では `methods[].calculation`、状態段の電子親和力では `data.operations` の `compute.endpoints` で指定します。縦の線は候補の反応を表し、どの段もすべての候補に成立・不成立・未確定・適用外のいずれかを記録します。線と印は模式図です。

| 検査・判定段 | 何を読み、何を決めるか | 手元の資料・追加取得・計算をどこで指定するか |
|---|---|---|
| 状態表現・保存則・式の整合（常時） | 気相反応では、各状態の元素数・電荷・明示核種を量論係数で合計し、両辺を比較する。核種の指定が片側で不足し、対応を確定できなければ未確定。壁と粒子を交換する反応では気相だけの保存則は適用外。式整合は粒子の役割と宣言した過程の対応を調べ、励起・脱励起の向きには端点資料も使う。 | 組成と電荷は候補生成時点の状態定義を使う。保存則は状態整合段の合否や粒子質量 `mass_amu` の取得に依存しない。`conservation`・`consistency` は保存・表示に使う名前で、`layer` として記入できない。 |
| 状態整合 `state`（既定） | 各状態がどの構造・相・電荷・内部状態を指すか、存在を支持する記録があるか、該当する基底陰イオンが電子を束縛するかを個別に判定。反応には参加状態を集約する。 | 手元の状態定義・資料と `case.structures` を照合。`for: [state]` で分子構造をPubChem、原子の電子項・準位をNIST ASDから補完できる。段内に `methods` 欄はないが、必要量には一般操作を割り当てられる。例は基底陰イオンの電子親和力に対する `compute.endpoints`。 |
| 熱力学 `thermochemistry`（既定） | 種の熱化学資料を評価し、共通参照の生成量から定める反応ΔH、および評価温度における標準ΔH°・ΔG°の利用可否を個別に記録する。適格な直接反応記録も照合する。 | `case.thermochemical_reference` で温度・標準圧を指定。手元のNASA7等、取得可能な種別物性（例：WebBookの生成熱）、`methods` の `endpoints`（生成量）・`thermal`（指定点の標準量）を使い分ける。ΔH°・ΔG°を整合した組として渡すには `standard_thermochemistry_pair` を納品要求に指定する。 |
| 固有エネルギー `energy`（既定） | 始終状態の内部エネルギーと出口に許される運動・交換条件の両立を調べる。資料があれば、電離しきい値と電離エネルギーの関係なども過程別に照合する。 | 入射エネルギーを与えず実行できる。手元資料、取得操作、`methods` の `endpoints`（0 K端点差・電離・電子親和力）や `electronic / levels`（対応する励起量）。指定できる量とモデルの組は下表の範囲。 |
| 反応資料 `reaction_evidence`（既定） | 対象の始終状態・過程・必要な場合は表面材質も照合し、そのチャネルを直接支持する適格な宣言の有無を記録する。 | 段内は `layer` のみ。現在の資料集合の反応記録を読む。この段にオンライン反応DBや計算法を結び付ける欄はない。 |
| 入射条件 `collision`（任意） | 入射粒子対・運動条件を束縛し、必要なら質量と座標系を用いて、比較可能な端点・しきい値に対する必要条件を調べる。 | `single / pairs / thermal` の一つ。明示した `for: [collision]` で対応する必要量の補完が可能。熱分布を指定した場合の単一エネルギー点比較は対象外。段内で任意の衝突計算法を選ぶ欄はない。 |
| 断面積 `cross_section`（任意） | 対応チャネルの原断面積データについて、対象・量・単位・独立変数・適用条件を照合して利用可否を返す。指定エネルギーの一点値は別の量要求。 | 段内は `layer` のみ。手元の数値記録を使用。追加資料を保存済み候補に結び付ける入口は `ingest`。この段からの外部照会や物性計算の指定はない。 |
| 速度係数 `rate_coefficient`（任意） | チャネル、反応次数と単位、温度・衝突条件等を係数の定義・適用域と照合し、モデルでの利用可否を返す。断面積の利用可否と独立。 | 段内は `layer` のみ。手元の係数・対応モデルを使用。外部DBの照会・任意の分布平均エンジンの起動を指定する欄はない。 |

各段は同じ候補集合を評価します。通常の反応納品では保存則・式整合・参加状態の同定・存在支持を必須とし、固有エネルギー収支が反証された枝を除きます。ほかの判定を必須にする場合は `delivery.verdicts` に実行した命題と必要な結論を指定します。個々の値・曲線まで引き渡すときは `delivery.quantities` に要求します。採否と必要量を適用した後、残った集合の中で全反応物の到達性を評価します。

### 状態の入力と補完

`case.structures` でガス・供給・明示式の参加状態にSMILESを与えられます。`{from: evidence}` は `structure_identity` として照合した構造を解析と計算に使う指定です。採用した対応は `metadata.input_structure_bindings`、候補外の原記録は `scientific_records` に残ります。構造一致には `providers / methods / collections / record` で資料を選び、`use` は数値の資格を選ぶ用途に使います。

初期資料は `data.initial` で一度読み込みます。`data.operations[].for` には有効な `state / thermochemistry / energy / collision` または `delivery` を指定します。`when: missing` は対象量が不足するときの補完、`always` は既存値があっても該当要求の実行を試みる指定です。特定の量の判定に取得操作を結び付ける場合は、その段の `methods[].reference.acquire` で操作IDを指定します。`reference: {local: true}` で照合する集合には、その実行中に取り込んだ補完資料も含まれます。[取得元・対象・指定方法](data_sources.md#取得先と結果の確認)

状態段のPubChem操作は対象に合う構造が不足したときに使います。検索名だけを変える場合は `inputs.queries`、照会対象を限定する場合は `inputs.species` を指定します。ASDを割り当てると、対象になる原子・原子イオンの電子項も要求されます。存在支持が成立していても項が未同定なら、項を求める照会が生じます。

基底陰イオンの電子親和力を補う例は `{id: state_affinity, operation: compute.endpoints, for: [state]}` です。対応する中性親状態、計算する状態・多重度とモデルが必要です。端点計算の原本から電子親和力を採用できても、電子束縛の判定にはその根拠に対する審査が別に必要です。[量と審査範囲](registry_data_guide.md#出典と資格)

納品要求のうち `structure_identity` は状態段の取得にも渡り、`standard_thermochemistry_pair` は組が指定する温度・標準圧での成分量を熱力学段の方法にも結び付けます。他の独立量では、値を納品できても、その段の実際の要求に該当しなければ段別方法の実績は `no_matching_stage_quantity` になり得ます。[要求の割当て](../src/reactgen_workflow/work.py)

一般補完の計算操作は `compute.endpoints`・`compute.electronic`・`compute.barrier`・`compute.thermal`・`compute.levels` です。有効な設定であれば、対象が0件でも資源と操作固有の入力を検査します。個別対象の構造・電子状態が不足するときは準備時に記録します。`enabled: false` で停止した操作の入力ファイルは読みません。NASA・CHEMKIN・ExoMolのファイルは独立した `acquire` で変換し、得たsnapshotを `data.initial` に指定します。[取得と変換](data_sources.md)・[計算入力とモデル](computation_design.md)

### 熱力学・エネルギーの判定方法

`assessments[].methods` は、各段で調べる量ごとに資料照合と物性計算を指定します。両方に同じ対象、量の定義、参照条件を使います。

| 欄 | 内容 |
|---|---|
| `quantity` | 下表の量名一つ、または同じ規則を使う重複のないリスト。`target` を省くとその量の共通規則になります。指定すると対象別の例外になり、電離・電子親和・励起では `related_state` で相手状態も限定できます。 |
| `reference` | `{local: true}` は読み込んだ資料を照合します。`{local: true, providers: [NASA]}` は適用する量の出典を限定します。`{acquire: 操作ID}` は `data.operations` に定義した取得先と検索条件を使います。[取得操作の書き方](data_sources.md#設定実行と取得失敗) |
| `calculation` | `operation`、対象に必要な `inputs`（モデル、基底、状態別入力など）、任意の `resources`。指定した対象についてジョブを準備し、当該実行で得た原本・対象・物理量を照合します。 |
| `judge_by` | `reference` は資料、`calculation` は今回の計算で判定します。両方を指定したときの既定値 `either` は一方で要件を満たせば成立します。片方だけを書けばその方法が既定です。 |

`data.selection` の資料採用方針と段内の `methods` を組み合わせられます。例えば全種の電離エネルギーに `{mode: prefer, methods: [evaluated]}` を指定し、Arだけで資料照合と端点計算を実行できます。資料経路には対象と完全要求に適用される採用規則が働き、段内でも `reference.providers` を限定した場合はその出典にも一致する記録を照合します。計算経路では今回実行したジョブの原本・対象・量を検査し、`judge_by` がどちらを判定に使うかを決めます。 NASA7から反応量を求める場合は、各種の同定・温度域・共通の標準圧を満たす係数の中から、その反応量の出典指定に沿って選びます。

| 段 | 量 | 計算 |
|---|---|---|
| `thermochemistry` | 標準反応エンタルピー `delta_h_standard_eV`、標準反応ギブズエネルギー `delta_g_eV` | `thermal`。指定温度・標準圧の気相RRHO。資料側では参加種に共通の評価点を含むNASA7等を使います。 |
| `thermochemistry` | 指定種の生成エンタルピー `enthalpy_formation_eV` | `endpoints`。生成参照と対応する熱化学サイクルが必要です。 |
| `energy` | 反応の0 K端点差 `state_energy_difference_eV`、状態対の電離エネルギー `ionization_energy_eV`、電子親和力 `electron_affinity_eV` | `endpoints`。衝突での全内部エネルギー差には別の定義を使います。 |
| `energy` | 励起エネルギー `excitation_energy_eV` | `electronic` または `levels`。分子電子状態、振動・回転準位それぞれのモデルの対象・帰属を照合します。 |

WebBookの電離エネルギーや生成エンタルピーには対象のCAS番号またはWebBook IDを指定します。任意の反応の標準ΔG°をWebBookから直接取得する設定は入力エラーです。外部由来のNASA7を使う場合は適格な資料を初期入力に含めます。表の換算・化学量論和は資料側でも行います。[取得先の能力](data_sources.md)・[気相計算の適用域](computation_design.md)

生成エンタルピーの資料には0 Kや298.15 Kなど異なる参照があります。方法別の `conditions` に参照点を保持します。参照未指定で状態量を照会した場合は、それぞれの値とともにこの欄を確認してください。反応の生成エンタルピー収支では参加種に共通の参照を使います。標準反応量を明示して温度を省いた場合は、その量に必要な追加入力を返します。

共通の計算条件は `calculations.<操作名>.inputs` と `.resources` で指定します。各判定規則は `calculation.operation` で操作を選び、必要な差分だけを `inputs / resources` に置けます。例えば `model: {basis: aug-cc-pvdz}` は、同じ操作で継承した電子計算法を保って基底関数を変更します。量全体、対象、相手状態まで指定した規則の順に具体化し、YAMLでの記入順によらず最も具体的な規則を使います。同じ範囲を重複して指定すると設定エラーです。反応式による指定には、`case.explicit_reactions` の一件に一意に対応する式を使います。すでに同定済みの反応は正規反応IDも使えます。

`calculations.states` には状態IDごとの座標または構造の準備条件、電子状態、多重度、熱計算で使う回転対称数・電子縮退度を定義します。共通の状態入力を利用するとき、個別操作の `inputs.states` との重複は設定エラーです。回転対称数と電子縮退度は熱補正に渡し、既存の親端点報告を使う熱計算はその報告の座標・モデルを使います。入力済みの状態を供給や探索候補に追加する効果はありません。[状態入力と熱計算の例](computation_design.md#有限温度の気相熱化学)

特定の反応だけ継承した計算を外す場合は、その反応の規則で `calculation: null`、`judge_by: reference` を指定できます。逆に資料を外すときは `reference: null`、`judge_by: calculation` を指定します。親端点を再利用する反応と新規に計算する反応を混在させる場合、電子計算モデルやCPU数は新規計算に使う規則に指定します。親端点を再利用する経路にこれらの指定が残れば、設定の検証時にエラーになります。

熱力学段で同一の反応・参照点・モデル・状態入力・資源を指定したΔH°とΔG°は一つの熱計算で求め、採用元は量ごとに指定できます。一般補完と明示した段の計算が重なる場合も、同じ実行内で一致した計算入力とその出力を共有します。成否と各操作が要求した量は[補完操作と実行記録](output_reference.md#補完操作と実行記録)で確認できます。

同一の基底状態だけが左右に同数ある弾性散乱では、熱力学段は厳密な相殺から反応ΔH°・ΔG°をゼロと評価できます。ただし、`methods[].reference` でその量を資料から採るよう指定すると、相殺だけでは原記録を提示できず、対応資料を欠く量は利用不可になります。数値が決まる根拠と、利用者が指定した採用条件の両方を確認してください。

設定した方法ごとの値・出典と最終採用元は `rgen records RUN --target ID --quantity 量名 --format text --detail` で確認できます。独立した値の要求と、特定の判定段で実際に評価された量の要求は区別して記録されます。[方法別の判定と保存結果](output_reference.md#判定と数値利用)

## 数値の採用要求

設定の `data.selection` は読み込んだ資料から数値・表現を選ぶ方針です。保存結果では `input.data_selection` に記録します。量を評価する依頼は `delivery.quantities` またはPythonの完全要求へ指定します。実際に使った方針は、`quantity_results` の該当要求の `selection_policy` で確認できます。原記録IDと `record_ref` は `rgen records` から辿れます。

| 適用順 | 入力 | 対象 |
|---|---|---|
| 1 | `data.selection.requests[]` | `request` と `selection` の組。定義、関連状態、条件、参照を含めた同じ完全要求に適用 |
| 2 | `data.selection.targets.<正規対象ID>.<量>` | 指定した状態または反応の同量 |
| 3 | `data.selection.quantities.<量>` | 全対象の同量 |

完全要求の条件・対象は量照会と同じ規則で正規化します。定義を省略した要求は定義未指定の要求に一致します。二つの異なる方針を同一の完全要求へ指定すると入力エラーです。

| 方針の項目 | 選択規則 |
|---|---|
| `mode` | `prefer`（既定）は `methods → providers → collections` と各リスト内の順で比較。リスト外はその軸の共通の後順位。 `only` は指定した全軸を満たす資料に限定 |
| `use` | `reviewed`（既定）、または `checked_calculation`。後者は原本と量固有のモデルを照合できた計算値も候補に加える。[計算値の受入](computation_design.md) |
| `methods` | `measured / evaluated / calculated / estimated / unknown` のリスト |
| `providers` と `collections` | 原記録の `provenance` にある識別子のリスト |
| `record` | 数値datasetのID、独立状態記録、または直接の反応量を持つ記録。共通の原記録IDを区別する場合は `record_ref` |

`only` には少なくとも一つの軸か `record` が必要です。個別記録の固定には対象別または完全要求別の方針を使います。既知providerの表記は選択時に共通化し、未知識別子とrecordは完全一致で比較します。NISTの機関名だけでは個別DBを決めず、明示したSRD番号を使います。原宣言と出典は保持します。

数値の採用方針を指定できる量と、物理対象を対応させてください。存在支持自体の範囲を変える採用設定はありません。

| 対象 | 指定できる量 |
|---|---|
| 状態のエネルギー | `enthalpy_formation_eV`、`ionization_energy_eV`、`electron_affinity_eV`、`excitation_energy_eV`、`proton_affinity_eV`、`gas_basicity_eV` |
| 状態の同定・物性 | `structure_identity`、`electronic_state_assignment`、`mass_amu`、`polarizability_A3`、`dipole_moment_D`、`collision_radius_A` |
| 状態の熱関数・点値 | `thermochemical_model` および下記のRRHO状態点 |
| 反応 | `rate_coefficient`、`cross_section`、`sticking_coefficient`、`energy_transfer_coefficient`、`state_energy_difference_eV`、`delta_h_standard_eV`、`delta_g_eV`、`threshold_eV`、`electronic_barrier_eV`、`zero_point_corrected_barrier_eV` |

原記録の `delta_e_eV` と `delta_g_standard_eV` に対応する要求名は、それぞれ `state_energy_difference_eV` と `delta_g_eV` です。

RRHOの状態点には `rrho_e0_eV / rrho_enthalpy_increment_eV / rrho_entropy_eV_per_K / rrho_gibbs_increment_eV` を指定できます。端点と単位は[熱化学値と出典](output_reference.md#熱化学値と出典)を参照してください。

採用できる資料は同じ対象・定義・条件・資格から決めます。数値記録の順位比較は同じ `kind / observable`、速度係数では同じ次数の代替内で行います。非重複の適用域は条件による絞り込みの対象です。同順位の適格資料が不一致なら `conflict` を返し、明示優先で採用値が決まった場合も `disagreements` に差を保持します。範囲外・不正の資料を外した後の代替と、優先資料の条件が未入力の場合は区別します。

端点差では、指定した優先軸に適格な直接量が一致すれば直接量を優先します。一致がなければ直接量と独立した導出値の比較が続きます。明示した直接量の `only` と固定 `record` はその直接記録に作用します。導出が使うIE・EA・準位差や質量は、各完全要求へ方針を指定します。NASAから標準ΔH・ΔGを導出する場合も、`only` は全構成元、`prefer` は最下位の寄与資料の順位を使います。[保存結果の整合](output_reference.md#保存結果の整合)

例えば、同じ枝の0 K参照差と全内部差の資料を別々に固定する場合は、下の記入例の反応IDと記録IDを自分の保存結果のIDに置き換えます。

```yaml
data:
  selection:
    requests:
      - request:
          target: rxn_0123456789ab
          quantity: state_energy_difference_eV
        selection:
          record: reference-origin
      - request:
          target: rxn_0123456789ab
          quantity: state_energy_difference_eV
          definition: total_internal_state_difference
        selection:
          record: complete-internal-change
```

## 必須量を課す範囲

- `delivery.quantities.per_state` は供給と納品検討枝の参加状態（電子を除く）に、指定した状態量を要求します。
- `delivery.quantities.per_reaction` の各要素に量名を書くと、その量を対象の全反応枝に要求します。`{quantity: cross_section, family: electron, process: ionization}` のように書くと、指定をすべて満たす枝にだけ要求します。`family` と `process` の片方だけでも指定できます。単一の枝に複数指定が当たると、必要量はその和集合になります。条件・対象が等しい完全要求は一度評価します。
- `exploration` が候補の範囲、`delivery.family / process` が納品を検討する範囲です。必須量の区分・過程は、その範囲内の枝に適用します。開発ツリーの `cases/h_mixed/config.yaml` は、電子電離だけに断面積を要求し、他の区分も同じ反応セットに含める例です。
- 必須量・納品範囲・図や表の照会では、`process: electron:ionization` と `{family: electron, process: ionization}` は同じ指定です。先頭が電子・イオン・中性・表面の正規区分名なら、最初のコロンまでが区分です。別欄の `family` と矛盾する指定はエラーになります。原資料固有の過程名も使えます。例えば `electron:experiment:line1` は電子衝突の原名 `experiment:line1` を選びます。
- `delivery.quantities.targets` は名前ごとに `target / quantity` と任意の `definition / related_state / reference / conditions` を指定します。状態量だけなら供給・探索・判定列を省略できます。供給がある通常実行で探索を空にするには `families: []` または `processes: []` を使います。
- 反応量は正規反応IDまたは向きのある反応式で要求できます。式を指定した場合はその実行で生成した候補と照合します。必要に応じて同じ要求の `family`、`process`、`roles`（例 `{donor: Ar}`）で限定します。該当が0件または複数件ならその要求を保留し、`needs` と引渡しの `source_run.unresolved_targets` に対象を残します。式の要求は候補生成や供給に作用しません。

納品の `family` または `process` を指定すると、`needs` と引渡しの `source_run.reaction_scope` に候補総数と範囲に一致した件数が出ます。これにより、探索で候補が生成されなかった場合と、生成した候補に指定の過程がなかった場合を区別できます。該当枝がゼロだった必須量は `rgen needs RUN --format text` で量名・区分・過程を確認できます。引渡し側では `source_run.scope_issues` に該当枝のない範囲指定を、`source_run.unavailable_requests` に該当対象で得られなかった量を収録します。[保存した採否と理由](output_reference.md#完全要求と納品の保存)

納品範囲を指定すると、採用する枝だけで全反応物の到達性を再評価します。区分だけを一覧したい場合は、保存結果の `families/` または `view --family` を使います。例えば電子電離で生成するイオンを後段で使う系では、探索・納品をイオン衝突に限定すると、そのイオンの供給経路も変わります。[区分別の出力](output_reference.md#衝突区分ごとの出力)・[納品判断の読み方](output_reference.md#完全要求と納品の保存)
