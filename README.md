# plasma-reactgen 2.0.0

指定したガス・供給粒子・物理条件から、プラズマモデルや反応を扱う熱流体モデルの入力に使う反応セットと必要な物理量を生成・供給する基盤です。中性ガスと明示供給から、電子・イオン・中性粒子の気相衝突候補を生成します。対象は弾性散乱を含むP0・P1です。断面積や反応速度係数が未取得でも、反応式、指定条件での候補経路、確認できた物理条件と未確定の理由を出力します。反応セットを使ったモデル計算は利用側が担います。

通常の入口は **対象・条件と必要量 → 保存済み資料 → 設定順の取得・計算 → 共通評価 → 利用できる反応セットと量**です。必要量は反応集合から展開し、各providerへ同じ対象・定義・条件を渡します。

通常解析 `analyze` はローカルの資料だけを使います。外部取得と重い計算は、`run` のproviders、または独立した取得・計算CLIで明示します。取得順、判定順、出典の採用順位は別の指定です。

必要量は完全な要求ごとに、保存資料と軽量な計算から評価します。任意の `thermochemistry`・`kinetics` 判定を省いても、明示したΔGや速度係数の照会は実行します。量の利用可否と、状態・チャネル・衝突条件についての命題は、それぞれの根拠と不足を返します。

粒子・構造の粒度は、利用先が区別する反応種・反応枝と、必要量を正しい対象へ適用するために必要な範囲に限定します。座標・初期配座・振動解析などの計算内部の詳細は原本として保持し、それだけを理由に反応種や通常の評価項目を増やしません。

基盤としてのゴールは、対応する反応範囲・物理量について、対象と条件を入力すれば、保存資料・外部取得・明示計算を組み合わせ、出典まで辿れる反応セットと利用可能な値を得られることです。到達条件は次の三つです。

- 取得・計算は同じ対象・量・定義・参照条件を受け取り、configで順序・省略・既存値への追加取得を指定できる。
- 値の採用は取得順と分離し、不足・競合・適用外をその量に限定して返す。部分資料や未審査の追加で、十分な根拠から決まる結論を失わない。保存結果も原記録の資格・適用条件と照合する。計算は準備した入力と一致する原本を使い、値は原本から再構成できる範囲だけを利用する。
- 判定と明示した必要量は同じ科学評価を使う。反応行・表・図は正規量結果と単一の納品判断から導き、全反応物の到達性と根拠を保持する。

計算エンジンの終了や値の充足だけで、実在反応の網羅、計算法の精度、機構全体の完成を宣言しません。[現在の対応範囲と拡張の境界](docs/core_design.md#拡張の境界)

候補集合だけを出すことと、利用先が必要とする量を揃えた反応セットを供給することは別の到達点です。必要な係数や対象の同定が不足する場合は、その用途で何を供給できないかを示し、候補出力や計算終了をモデル入力の完成と扱いません。

## はじめる

Python 3.11以上を使用します。ソース配布物（sdist）には `registry/`、出典とnotice、入力例、取得先台帳、文書を収録します。wheelをインストールする場合は `python -m pip install plasma_reactgen-2.0.0-py3-none-any.whl` を実行し、展開したsdistのRegistryを `--evidence PATH` で指定します。[収録データと配布条件](docs/source_license_policy.md)

展開したsdistまたはリポジトリから起動する例です。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe -m reactgen.cli analyze --input cases/ar/case.yaml --evidence registry --out result
.\.venv\Scripts\python.exe -m reactgen.cli view result --kind pathway --target Ar+@ground
```

`result/reactions.csv` に反応候補が、`result/judgments/energy.csv` に衝突エネルギー判定が入ります。経路図はコマンドが表示したPNGを開きます。ガスと供給だけを指定して候補を調べる場合は `rgen analyze Ar --supply e --out result` も使えます。以降の `rgen` は、仮想環境を有効にするか `.\.venv\Scripts\rgen.exe` に置き換えて実行します。

Windowsの実行制御で `rgen.exe` または `acquire.exe` を起動できない場合は、同じ仮想環境の `python -m reactgen.cli` または `python -m acquire.cli` を使います。

同梱例は供給から1段目までの候補を保存します。深さ上限で終了コード1が返っても、保存された結果は続けて表示できます。混合ガスの例では、電子衝突によるCF₃の生成候補と判定を確認できます。

```powershell
rgen analyze --input cases/ar_cf4/case.yaml --evidence registry --out cf4_result
rgen view cf4_result --kind energy --process dissociation
rgen view cf4_result --kind pathway --target CF3@ground
```

## config.yaml から実行する

同梱の[config.yaml](config.yaml)はArの既存資料を使い、必要な物性と各候補反応の端点差を照会します。

```powershell
rgen run --config config.yaml --out run_result
```

```yaml
case: cases/ar/case.yaml
evidence: [registry]
requirements:
  states: [mass_amu]
  reactions: [state_energy_difference_eV]
providers:
  - id: pubchem
    operation: acquire
    source: pubchem
    when: missing
persist: work/knowledge
output:
  directory: run_result
  selection:
    verdicts: {conservation: pass, consistency: pass}
    level_resolution: resolved
  views: [{kind: network}]
```

`requirements.states` は対象反応に参加する重粒子と明示供給の物性、`requirements.reactions` は対象反応全件の必要量です。特定の対象・定義・関連状態は `requirements.targets: {name: {target: Ar, quantity: ionization_energy_eV, related_state: Ar+}}` でも指定できます。生成量などの科学参照は `reference: {temperature_K: 0, basis: standard_elements}` で指定し、Caseの運転温度と区別します。式で指定する場合はcase.reactionsの一つに対応させます。requirementsは必須で、候補集合だけが必要なら `requirements: {}` と明示します。

`targets` は個別の量照会です。候補外の状態や、供給から未到達の明示反応でも、その量を評価できれば照会は完了します。その対象を供給に足したり、空の反応納品を失敗にしたりしません。集合として反応量を要求した範囲に枝がない場合は、その範囲が空である理由を返します。

量の不足を隠すために未知の枝を先に除外せず、対象集合から必要量を評価します。反証された枝はモデル向け集合へ入れません。必要量が揃った枝を選んでから、同じ集合で全反応物の到達性を確認します。供給に至る反応を量不足で外した場合、その後段も供給済みとは扱いません。

| 指定 | 責務 |
|---|---|
| case.screening | 探索範囲と任意の物理判定の実行順・省略。明示した必要量の評価は独立 |
| requirements | 必要な量。対象と条件は共通のCaseから展開 |
| providersの並び | 取得・計算の優先順。未実行の対象・量を同じ順で補完 |
| enabled: false | そのproviderを実行しない。保存済みの値は引き続き参照可能 |
| when: missing / always | 未充足の量だけ / 利用可能な量も取得・計算。既定はmissing |
| case.data_selection | 同定・資格・適用条件を満たす値の優先・限定 |
| persist | 新たに得た科学記録を保存し、次回も自動で参照するRegistry |
| output.selection | 保存済みの命題に基づく採否と群・成分の表現 |

数値を含む反応セットでは、`level_resolution` はモデルで追う粒子人口の指定です。`resolved` で群の供給を成分へ配分したり、群だけを使う後段を成分へ読み替えたりしません。`group` でも群と成分の人口を重ねません。指定した表現で供給・枝・必要量を揃えられない場合は表現を未確定とし、候補の代替枝と理由を保存します。群と成分が重なる数値集合で表現を未指定にした場合も選択が必要です。候補だけを調べる場合は、代替を併存させて確認できます。

`persist`は新規ディレクトリでも構いません。実際にsnapshotを得た時だけ原本とともに保存するので、取得が省略された場合の架空の成果物参照はありません。外部データのraw・manifest・計算原本をhash付きで管理します。取得元の実行能力は `acquire sources` と[データ取得](docs/data_sources.md)で確認できます。ファイルadapterは明示原本を使い、直接URLを台帳に持つ取得元では取得と変換をまとめて実行します。

providerは必要量がある場合だけ動きます。`always`も空要求から資料全体を取り込みません。UMIST・LXCat・CollisionDB・CHEMKIN・ExoMolの資料導入は独立した`acquire`でsnapshotを作り、`evidence`へ追加します。例えば`acquire umist rate22.rates --out work/umist`の後、`evidence: [registry, work/umist/snapshot.yaml]`を指定します。

計算も同じ要求を使います。例えばFとF+の入力を用意した次のproviderは、IEが不足する場合に必要な端点を共有して計算します。計算法・構造・座標・核種・多重度・電子状態などの物理入力を推測で埋めません。

```yaml
case:
  gases: [F]
  screening: {families: [], layers: [state]}
  data_selection:
    quantities:
      ionization_energy_eV:
        use: checked_calculation
        mode: only
        methods: [calculated]
requirements:
  targets:
    fluorine_ie: {target: F, quantity: ionization_energy_eV, related_state: F+}
providers:
  - id: endpoints
    operation: compute.endpoints
    inputs:
      model: {method: hf, basis: aug-cc-pvdz}
      states:
        F:
          atoms: [F]
          geometry: [[0, 0, 0]]
          units: bohr
          multiplicity: 2
          electronic_state: ground 2P
        F+:
          atoms: [F]
          geometry: [[0, 0, 0]]
          units: bohr
          multiplicity: 3
          electronic_state: ground 3P
    resources: {threads: 1, memory: '1 GiB'}
output: {directory: fluorine_result}
```

`compute.thermal`はCaseの温度・標準圧と対象反応から熱補正を行い、親端点を指定しなければ必要な状態のアーカイブを共有計算します。端点差を代わりの要求として作らず、標準H/Gの正の分数量論もその係数で評価します。`compute.levels`は明示親アーカイブとモード指定を使います。電子項と経路障壁には、それぞれ電子状態モデルや原子対応等の明示入力が必要です。設定から要求した障壁は、その反応の過程・安定化条件を成果物にも保持し、同じ枝の量として評価します。[計算仕様](docs/computation_design.md)

外部資料の構造を入力として使う場合は、対象を明示します。次はCID 962の宣言を取得し、水の構造入力として照合する例です。

```yaml
case:
  gases: [H2O]
  structures: {H2O: {from: evidence}}
  screening: {families: [], layers: [state]}
  data_selection:
    quantities:
      structure_identity: {mode: only, providers: [pubchem]}
requirements: {}
providers:
  - id: pubchem
    operation: acquire
    source: pubchem
    inputs: {queries: {H2O@ground: '962'}}
output: {directory: water_structure}
```

`structures`はガス・供給粒子・明示反応の参加状態へ指定できます。複数の構造が残れば保留し、必要なら`data_selection`の`record`で選びます。核種未指定から特定核種を補いません。取得した宣言はimportedのままで、構造の入力利用から存在や反応の支持を導きません。RDKitが利用できない場合も生のSMILESと原本を保管し、検証不能を未収録と区別します。

計算providerの`states`には同じ対象名を使えます。構造が解決すると、計算対象・反応式・条件も同じ構造付きIDへ束縛します。例えば`H2O: {multiplicity: 1, electronic_state: 'specified singlet', initial_geometry: {method: etkdgv3, seed: 42}}`は、選択したSMILESから再現可能な初期配座を作ります。元の構造記録への参照も計算入力へ残します。準備では座標を生成せず、端点・電子項・障壁のワーカー内で生成・検証し、最適化後の構造も照合します。単一の初期配座であり、最安定配座探索ではありません。

重い端点・電子準位・障壁計算は子プロセスで実行します。`resources: {threads: 1, memory: '1 GiB', timeout_s: 3600}`で計算ごとの上限を指定でき、既定は86400秒です。実効値・終了状態・標準出力・標準エラーを`execution.json`等へ保存します。時間切れ・異常終了の途中snapshotは自動採用せず、原本を部分成果物として残します。既存親を使う熱補正・準位計算はローカル処理です。

原記録はimportedのまま保存します。`use: checked_calculation` は、原本と報告、対象・量・定義・参照、対応モデルから再構成した数値が一致する計算値を利用候補に加える指定です。既定はreviewedで、計算精度・状態の実在・チャネルの観測支持を追加しません。端点・熱補正・調和/剛体回転準位・対応する断熱電子項差・指定経路の障壁を扱います。数値利用には対象量の再構成に必要な原入力と原出力を揃えます。

`run_result/result/result.yaml`が全候補と要求量の正規結果です。`quantity_results` に完全要求・採用方針・値・条件・出典を、`delivery` に納品する反応ID・対象範囲の採否・人口表現・完了理由を保存します。`selected/reactions.yaml`とCSV、`selected/data.yaml`、図は、この同じ結果と納品判断から作ります。未充足の量と採否保留はneeds.yamlとrun.yamlにも残します。終了コードは指定範囲・必要量・採否・永続保存等が完了なら0、未完了なら1、入力不正・保存失敗なら2です。新規または空の出力先を使用します。[設定実行の公開仕様](docs/output_reference.md#設定実行と必要量の照会)

## 入力

最小入力は中性基底ガスのリスト `gases` です。電子を外部から供給する場合は `supplies: [e]` または `--supply e` を指定します。系内で生成する電子を使う経路は、その生成反応の支持も必要とします。

| 指定したい内容 | 入力 | 作用する範囲 |
|---|---|---|
| 系に供給する粒子 | `gases` と `supplies` | 候補生成の開始粒子と経路の供給。電子、イオン、励起状態は `supplies` |
| 個別に調べる反応式 | `reactions` | 自動生成の有無にかかわらず、指定した式を同じ判定と経路照会へ追加 |
| 読み込む資料 | `--evidence PATH` | Registryディレクトリ、スナップショット、overlay。複数指定可。省略時は組込みの候補生成と物理判定で調査 |
| 判定・計算に使う物理条件 | `conditions` | 指定した衝突エネルギー、温度等を、その量・条件を必要とする命題や数値評価に適用 |
| 探索する反応と実行する判定 | `screening` | 衝突区分、過程、任意の判定の有無と実行順。省略時は従来の全判定 |
| 優先・限定する出典 | `data_selection` | 量ごと、または対象と量ごとに適格な記録を選択。記録の資格や適用条件は引き続き評価 |
| 候補を探索する範囲 | `limits` | 探索の打切り・機械生成の範囲。部分結果にも打切り理由を保存 |

同梱の `cases/ar/case.yaml` は、供給した電子と基底Arの衝突を重心系17 eVで調べる例です。自分のYAMLは `rgen analyze --input input.yaml --evidence registry --out result` で読み込めます。

```yaml
gases: [Ar]
supplies: [e]
conditions:
  collision_energy_eV: 17
  collision_energy_frame: com
  projectile_state: e
  target_state: Ar
limits:
  max_atoms: 1
  max_depth: 1
```

- `collision_energy_eV` は単一の衝突エネルギーです。`com` は重心系を表します。衝突相手を指定すると、その指定に合う枝だけに適用します。`lab` からの換算には入射粒子、標的、`target_at_rest: true` と対応する質量を使います。`electron_energy_eV` と `ion_energy_eV` を換算に使う場合、入射粒子はそれぞれ電子とイオンです。温度や平均エネルギーを衝突エネルギー上限として流用しません。
- `structures: {C2H4: 'C=C'}` で明示SMILESを結び付けられます。構造演算は `python -m pip install -e ".[structure]"` で利用できます。供給・明示反応のSMILESは元素と電荷を照合し、判明した矛盾は入力エラーになります。RDKitを利用できない場合は明示構造を検証未確定として保存し、可能な組成探索を続けます。衝突相手が一意に決まらない場合は完全な状態IDを指定します。
- Registryに状態と構造の審査済み根拠があり一意に照合できる気相種は、同じ粒子を指す状態名と構造付きIDを候補登録前に統合します。明示した構造の指定を優先し、異性体・核種・準位はそれぞれ区別します。反応資料の係数は、その資料が対象とする状態に適用します。
- 状態名の `+`・`-` は科学的な区別として保持し、Unicodeの同じ符号表記を揃えます。SMILESで核種を指定した原子の骨格を保つ電荷変化では、その核種を生成物へ引き継ぎます。分子の電荷変化だけから構造や電子状態を補いません。
- `limits` は有限探索の上限です。既定値は深さ12、状態300、反応10000、試行100000、離脱原子数2、機械生成の絶対電荷1です。`max_atoms` は既定で最大入力粒子の原子数の2倍です。状態数の上限に達しても、登録済みの状態で閉じる候補の探索は他の上限まで続けます。採用した候補の端点差には、資料で同定した基底参照も使えます。`surfaces` は既存資料の照合範囲を指定します。
- 未解像の粒子からの機械探索を絞るには、`limits: {expand_unresolved_states: false}` を指定します。機械生成の入射側は解像済み状態と明示供給に絞られます。集約種を含む生成物と、資料由来・明示指定の式は引き続き候補に入ります。既定の `true` では、未解像の粒子も機械探索の入口に含めます。[励起状態の現行の扱い](docs/core_design.md#現行の扱いと制約)
- 数値モデルが参照する条件には `gas_temperature_K`、`electron_temperature_eV`、`ion_temperature_K`、`surface_temperature_K`、`electron_energy_eV`、`ion_energy_eV`、`reduced_field_Td` があります。必要な条件は個別の結果や `rgen needs result --detail` から確認できます。出典の優先・限定に使える識別子は `rgen records` で確認できます。[数値の採用要求](docs/output_reference.md#数値の採用要求)

### 探索する反応と判定を選ぶ

以下は電子・イオン衝突の一部を調べ、断面積・速度係数の利用評価を省く入力です。`rgen analyze --input input.yaml --evidence registry --out result` で実行します。供給から生成される Ar⁺ を次の衝突に使うため、深さを2以上にします。

```yaml
gases: [Ar, O2]
supplies: [e]
screening:
  families: [electron, ion]
  processes: [elastic, 'electron:excitation', 'electron:ionization', 'ion:charge_exchange']
  layers: [state, energy, reaction_evidence]
conditions:
  collision_pairs:
    - {projectile_state: e, target_state: Ar, collision_energy_eV: 17, collision_energy_frame: com}
    - {projectile_state: Ar+, target_state: O2, collision_energy_eV: 1, collision_energy_frame: com}
limits: {max_depth: 2, max_atoms: 2, expand_unresolved_states: false}
```

`families` は `electron`、`ion`、`neutral`、`surface` のうち対象とする区分です。`processes` は [反応別対応表](docs/reaction_judgment_matrix.md) の過程名または保存済み反応の `process` を指定します。例えば `elastic` は対象区分すべての弾性散乱、`ion:elastic` はイオン衝突の弾性散乱を選びます。両欄を指定すると両方に合う枝を探索します。各欄の省略は制限なし、空リストは該当なしです。対象外の枝は後続経路の中間段にも使いません。資料固有の過程名も指定できるため、正しい書式でも一致する枝がゼロの場合があります。個別に入力する `reactions` もこの範囲に含めてください。

中性粒子による消光だけを調べる例は、`gases: [He]`、`supplies: [Ar@1s5]`、`screening: {processes: ['neutral:quenching'], layers: [state, energy, reaction_evidence]}` です。放電中の生成段も調べる場合は供給を電子と基底ガスにし、消光より前の過程を `processes` に含めます。

`layers` に並べた任意判定をその順に実行します。省略時の順序は `state`、`thermochemistry`、`kinetics`、`energy`、`reaction_evidence` です。空リストでは必須の整合だけを調べます。保存則、核電荷と粒子の電荷の整合、宣言した過程の式形は自動で確認します。`energy` を指定する場合は、端点の状態や束縛の反証を参照できるよう、`state` を前に置きます。励起・失活の方向を照合する準位差は、式・過程の整合を確認する際にも必要です。

| 判定 | 主に設定する内容 |
|---|---|
| 保存則・式と過程の整合 | `gases`、`supplies`、`structures`、個別の `reactions` で対象状態、式、過程、安定化の扱いを指定 |
| `state` | 構造・電荷・核種・内部状態の指定と対応する状態資料。電子親和力などの採用先は `data_selection` |
| `energy` | `conditions.collision_pairs` で入射対ごとのエネルギーと座標系。実験室系の換算には標的静止の指定と質量。端点値や準位の出典は `data_selection` |
| `thermochemistry` | 当該過程の宣言エネルギー関係を比較。形成量・熱関数・反応量の出典は `data_selection`。有限温度の必要量は `requirements` と温度・標準圧を指定 |
| `reaction_evidence` | `--evidence` で、生成物・状態・過程を区別したチャネルの資料を用意 |
| `kinetics` | 数値資料が要求する温度・衝突エネルギー等を `conditions` で指定。元量・係数の出典は `data_selection` |

熱流体向けに標準Gibbs量を使う場合は、configの `requirements.reactions: [delta_g_eV]` と温度・必要な標準圧を指定します。この量は `thermochemistry` 判定の有無にかかわらず評価します。任意判定を省いたことや、要求していないΔG・Kを不足として数えません。採否条件を指定しなかった枝も根拠とともに保存されます。[保存後に反応セットを選ぶ方法](#結果と経路)

### 調べる反応式を追加する

分析したい式が決まっている場合は、入力YAMLに `reactions` を追加します。下の例は同梱Ar入力へ追記できます。`process` には `elastic`、`ionization`、`charge_exchange`、`penning_ionization` などの過程名を指定します。判定の範囲は[反応別対応表](docs/reaction_judgment_matrix.md)を参照してください。

```yaml
reactions:
  - equation: 'e + Ar -> Ar+ + 2 e'
    process: ionization
  - equation: 'e + Ar+ -> Ar^2+ + 2 e'
    process: ionization
```

書式は ` -> `、粒子の区切りは ` + `、量論係数は `2 e` のように書きます。第三体 `M` は両辺に書きます。構造や核種を区別する反応では、両辺に完全な状態IDを指定します。生成物の短縮名は、入力での明示割当てまたはRegistryで確認済みの状態名と一致する場合に構造へ結びます。[状態と物性の設計原則](docs/core_design.md#状態の同定と物性の適用)

励起状態を指定するときは、個別準位の `Ar@1s5` と集約種の `Ar@4s;kind=electronic;resolution=lumped` のように状態IDを使い分けます。`Ar*` は励起先を特定しない表記です。[状態IDと出典範囲の記入方法](docs/registry_data_guide.md#対象と反応)

自動生成・資料と同じ候補IDの反応は一つにまとまります。明示式の反応物が探索で揃い、収支と過程の式形に反証がない場合は、その生成物から後続候補も探索します。探索が打ち切られた式や未到達の式も個別に判定します。経路は `gases` と `supplies` から始まり、他の候補と同様に全反応物の到達を求めます。文献による支持は読み込んだ資料から判定します。[公開出力仕様](docs/output_reference.md#正規結果)

上の明示式を追加し、同梱例の `conditions` と `limits` を下記に置き換えると、基底ArとAr⁺への電子衝突を一度の解析で比較できます。各組は実際の二粒子の状態に対応します。記載外の組はエネルギー判定の適用外として保存します。入射エネルギー依存の係数も、資料の座標系と該当する入射対を照合します。同じ組で別のエネルギーを比較する場合は別の入力として解析します。[条件の公開仕様](docs/output_reference.md#計算と経路)

```yaml
conditions:
  collision_pairs:
    - {projectile_state: e, target_state: Ar, collision_energy_eV: 17, collision_energy_frame: com}
    - {projectile_state: e, target_state: Ar+, collision_energy_eV: 28, collision_energy_frame: com}
limits: {max_atoms: 1, max_depth: 2}
```

上の明示式と条件で解析し、`rgen view result --kind network --checked --target 'Ar^2+@ground'` を実行すると、二段分の判定理由を経路から辿れます。
指定した衝突対の状態が保存候補に見つからない場合は、端末の概要とネットワークHTMLに表示します。

原子・結合の対応を必要とする過程は、式だけでは変換の整合が未確定になる場合があります。安定化を指定する場合は `stabilization` に宣言を記載します。宣言したエネルギー交換を扱うモデルが必要な場合、その不足は衝突エネルギー判定に残ります。

## 結果と経路

`analyze` は `result.yaml` に正規結果を保存し、同じディレクトリに一覧と判定別の表を出力します。探索が部分的に終わる場合は、得られた結果を保存して終了コード1を返します。形式・入力エラーは2です。

| 開く場所 | 確認できること |
|---|---|
| `reactions.csv` | 反応式、衝突区分、過程、安定化、主要判定、反応ID |
| `states.csv` | 状態の相、準位の区分・解像度、構造、経路照会に使う状態ID |
| `judgments/conservation.csv`、`consistency.csv` | 元素・電荷・核種の収支、宣言した過程の式形や対応を各表で確認 |
| `judgments/energy.csv` | 反応に照合した衝突対・入射値と座標系、重心系エネルギー、端点差、余裕、未確定理由 |
| `judgments/reaction_evidence.csv` | チャネルを支持する資料と、保存された出典の閾値。入射条件での端点収支は `energy.csv` |
| `judgments/thermochemistry.csv`、`kinetics.csv` | 熱化学値と参照条件、係数の利用結果を各表で確認 |
| `judgments/state-*.csv` | 個々の状態について保存された判定 |
| `graphs/`、`selection/` | `view` で指定した図、または絞り込んだ表を作成したときに使用 |

表は反応ID・状態IDで対応します。`--family` は衝突区分、`--process` は宣言した過程または確認済みの重粒子準位移行の分類で反応を選びます。`--require` で保存判定、`--require-computed` で計算済みの量を指定できます。条件を繰り返すと、すべてを満たす反応だけを抽出します。同じ条件は `csv`、`pathway`、`network` と `needs` に使えます。経路は選んだ集合内で全反応物への到達性を確認します。物理条件を変える場合は入力を編集して再解析します。

`energy` は名目端点差と指定衝突条件での必要条件です。異なる適格な点値を比較できるか、一つの適格な記録から端点差とその幅が決まる場合、同じ条件での比較を `energy_comparison` に保存します。比較した根拠の範囲で必要条件が成立する枝を使うには `--require energy=pass --require energy_comparison=pass` を指定します。点値だけの枝も含めて調べるときは `--require energy=pass` を使います。幅や値が境界をまたぐ枝は `--require energy_comparison=unknown` で確認できます。

同じ反応に集約準位とその成分が含まれる場合、`--level-resolution group` は群を使います。`--level-resolution resolved` は、確認済みの群の範囲を個別枝で覆えるときに置き換えます。不足があれば、選択結果に残した表現とその理由を示します。

```powershell
rgen view result --kind csv --family electron --process ionization --require conservation=pass --require consistency=pass --require energy=pass
rgen view result --kind csv --judgment energy --verdict unknown
rgen records result --target rxn_60cb094f8f47 --quantity delta_e_eV
```

Arの同梱例では、1つ目のコマンドが `selection/reactions.filtered.csv` に電離候補を抽出します。2つ目は `selection/energy.filtered.csv` にエネルギー判定が未確定の候補と理由を出します。`rxn_60cb094f8f47` は基底Arの電離の行にある `id` です。`records` は、対象に保存された記録と計算に使用した出典を表示します。

熱流体向けに指定温度の標準熱化学量が得られた反応を選ぶ例です。configの `requirements.reactions` へ `delta_g_eV` を、Caseへ `conditions.gas_temperature_K` と必要な `conditions.thermochemistry_standard_pressure_Pa` を指定して `run` を実行します。標準エンタルピーは `delta_h_standard_eV`、形成量の参照温度での差は `delta_h_eV` として個別に要求できます。保存後は次のように値を持つ枝を確認できます。HTMLでは選んだ反応のつながりと値・条件を確認できます。

```powershell
rgen view run_result/result --kind csv --require conservation=pass --require consistency=pass --require-computed delta_g_eV
rgen view run_result/result --kind network --require conservation=pass --require consistency=pass --require-computed delta_g_eV
rgen needs run_result/result --process reactive_scattering --require conservation=pass --detail
```

### 図で調べる

| 目的 | コマンド | 図の読み方 |
|---|---|---|
| 各枝のエネルギー余裕を比較 | `rgen view result --kind energy` | 衝突対ごとのSVGで、同じ反応式に対する各推定値の余裕をゼロ線で比較。値が得られなかった枝の理由はエネルギー表で確認 |
| 一つの判定の内訳を比較 | `rgen view result --kind judgment --judgment energy` | 一つの判定を一枚のSVGにし、衝突区分ごとの件数と割合を表示 |
| 一反応の参加状態を確認 | `rgen view result --kind reaction --reaction rxn_60cb094f8f47` | 反応物から生成物への方向と量論係数をSVGで表示。弾性散乱も指定できる |
| 対象種へ至る経路を確認 | `rgen view result --kind pathway --target Ar+@ground` | 全反応物・生成物と量論を矢印で表示。後続反応を支える生成物だけを次の反応へ接続 |
| 反応を検索して詳細を辿る | `rgen view result --kind network` | 任意のHTML。過程・適用した衝突入力・判定で反応一覧を絞れる |

図は既定で `graphs/` に保存されます。`--out DIR` で保存先を指定できます。エネルギー余裕が正でも、過程固有の出口条件や発生を支持する証拠は別に確認します。経路図では同じ反応段の供給電子を一つにまとめ、その段で終わる出射電子も一つにまとめます。後段を支える電子は保存された支持関係でつなぎます。矢印の数字は各反応の量論係数です。行列PNGは、各反応列への各状態の参加と役割を概観できます。

経路は明示供給からのAND到達性です。明示された全反応物に支持が必要です。`candidate` は保存則に反する枝を外し、`conditioned` はさらに宣言した過程、指定条件でのエネルギー収支、参加状態の保存済み反証を適用します。未確定や適用外の枝は理由付きで残ります。たとえばAr例のエネルギーを0 eVに変えると直接電離の枝は外れます。指定した衝突対の条件が及ばない別経路は候補に残ることがあります。弾性散乱は反応一覧・近傍図から確認できます。正味生成がある反応だけが生成元になります。

```powershell
rgen needs result --data-missing --detail
rgen view result --kind pathway --checked --target Ar+@ground
rgen view result --kind matrix
```

`--checked` は保存則、過程、衝突エネルギーの必要条件が成立した枝を対象とし、未同定の参加状態を含む枝と供給を除きます。明示SMILESには保存したグラフ検証、資料内の構造IDには対象状態と厳密に一致した審査済みの証拠を使います。状態の存在や束縛に反証がある枝と供給も除き、枝に残る参加状態の未確定な証拠は判定への参照を付けます。`--checked` と採否条件を併用すると両方が適用されます。`--seed` は照会時の供給を置き換えます。`--target STATE --via REACTION_ID` は、対象種を生成する指定枝と、その枝を支える供給・前段の経路を表示します。反応の発生、分岐、速度、支配経路の判断には個別の根拠と条件が要ります。[経路の公開仕様](docs/output_reference.md#計算と経路)

[Arの段階電離](docs/reaction_judgment_matrix.md#arの段階電離を通常入力で辿る)、[H＋D₂からHDへの交換](docs/reaction_judgment_matrix.md#明示同位体からhdへの候補経路を調べる)、[CF₄/O₂の酸化経路](docs/reaction_judgment_matrix.md#cf₄o₂の酸化経路を調べる)には、根拠の入力から経路出力までの実行例があります。

### DNT向けのイオン・中性衝突の前処理

`rgen view result --kind dnt` は `dnt/` に粒子対一覧 `dnt_pairs.csv`、反応チャネル一覧 `dnt_channels.csv`、物性宣言と計算の根拠を持つ `dnt_inputs.yaml` を出力します。CSVは表計算ソフトで開き、粒子対、過程、判定で絞り込めます。イオンが探索範囲に入るよう供給または探索深さを指定します。外部ソルバーへの受け渡しには、状態範囲とチャネルの確認、物性・モデル条件の選択、入力形式の変換が必要です。[DNT向け出力の仕様](docs/output_reference.md#dnt向けの出力)

反応表・経路と同じ採否条件で渡す場合は、例えば `rgen view result --kind dnt --process charge_exchange --require energy=pass --level-resolution resolved` を指定します。絞り込み結果は `selection/dnt/` に保存されます。粒度を指定せず候補を調査する場合は、チャネルCSVの `overlapping_reaction_ids` で確認できた重複を確認できます。

## 証拠を追加する

保留の理由と担当作業は `rgen needs RESULT --detail` で確認できます。構造・条件・計算法などの必要な物理入力を与えると、runの共通要求から直接計算します。単独の `rgen-compute prepare` も同じ要求と物理入力を使い、過去の診断一覧をjobへ変換する経路は持ちません。[構造の取得](docs/data_sources.md)・[計算準備](docs/computation_design.md#共通要求から端点ジョブを準備する)

目的生成物から作業を絞るには `rgen needs RESULT --target STATE_ID --require energy=unknown --detail` を使います。保存結果の条件付き経路で、その状態までの最小段数を満たす全ての生成案をたどります。その集合の中で、指定の判定や `--level-resolution` を適用して作業を絞ります。到達性には、反証されていない保留枝も使います。[出力仕様](docs/output_reference.md#補助表図)

`--evidence registry --evidence overlay.yaml` は、同梱Registryと手元の追加資料を同時に読み込みます。参照したパスが存在しない場合は入力エラーになります。元の量と係数としての利用可否を調べるには、`rgen records result --target ID --quantity cross_section --detail` を使います。

例として、Hを含む入力の断面積でIAEA CollisionDBの記録を優先するには、以下をYAMLに追加します。`prefer` は適格な代替候補を許し、`only` は該当する出典だけに限定します。記録を一件に固定する場合は `data_selection.targets` で対象IDと量を指定します。[採用要求の入力欄](docs/output_reference.md#数値の採用要求)

```yaml
data_selection:
  quantities:
    cross_section:
      mode: prefer
      providers: [iaea_collisiondb]
```

`acquire` で取得・変換した記録を `rgen ingest` で既存候補へ照合します。overlayを `--evidence` で読み直して結果を調べます。物理対象が同定済みのsnapshotは `rgen adopt` へ直接渡せます。照合、審査、採用は別の操作です。複数の出典は独立した記録として保持します。[取得・照合・採用](docs/data_sources.md)・[記録形式と語彙](docs/registry_data_guide.md)

状態の0 K端点差、対応範囲の振動・回転・電子準位、有限温度の気相熱化学、指定経路の0 K障壁は、`rgen-compute` から個別に計算できます。原子・イオンの電子準位は `acquire asd --assign`、二原子分子の分光準位は `acquire exomol` で取り込めます。参照専用の `snapshot.yaml` は `--evidence` で読み込みます。反応に対応した標準反応量と障壁は `reaction_quantities.csv` とネットワークの反応詳細に表示します。 [独立計算の適用範囲](docs/computation_design.md)・[分光資料の取得手順](docs/data_sources.md#原子準位熱化学物性)

## 既存データと開発

- 保存結果はschema 5・形式12を使います。生成と読込みは同じ現行仕様に従い、出典の採用は`data_selection`で指定します。[保存仕様](docs/output_reference.md#保存結果の整合)
- 実装の変更は[開発指針](AGENTS.md)に従い、[品質確認](docs/quality.md)の既存入口を使います。開発用依存は `python -m pip install -e ".[quality]"` で導入できます。

| 資料 | 参照する内容 |
|---|---|
| [現行設計](docs/core_design.md) | モジュール間の依存と処理・判定の責務 |
| [公開出力仕様](docs/output_reference.md) | 保存形式・量の採用・経路 |
| [反応別の対応範囲と根拠](docs/reaction_judgment_matrix.md) | P0・P1の過程・判定式、科学記録の役割、入力例、一次根拠 |
| [取得・照合・採用](docs/data_sources.md) | 取得コマンドと物性の取得・算出 |
| [記録形式と語彙](docs/registry_data_guide.md) | Registry、スナップショット、overlayの入力形式 |
| [収録データと配布条件](docs/source_license_policy.md) | 出典、適用条件、notice、第三者資料 |
