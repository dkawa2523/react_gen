# 独立した気相計算の使い方と設計

必要な気相の端点・準位・熱化学量・指定経路の障壁を、入力した物理モデルで補うためのガイドです。まず量の定義と参照点を選び、状態・構造・核種・モデルを揃えます。計算後は原出力から、その量を指定の反応や状態に使える条件を確認します。[候補生成と証拠評価の責務](core_design.md)

## 計算を選ぶ

| 操作 | 得られる量 | 入力で決めること |
| --- | --- | --- |
| `endpoints` | 0 K端点差、対応する解離エネルギー・断熱IE/EA・標準形成量 | 状態と構造、理論水準、対象量、形成量に必要な原子参照 |
| `levels` | 基底からの調和振動・限定された剛体回転の準位差 | 親端点報告、モード・量子数、回転モデルの適用範囲 |
| `electronic` | 対応する電子項間の断熱準位差 | 電子項の帰属、同じ核系の端点と電子状態モデル |
| `thermal` | 指定温度・標準圧での気相の標準反応エンタルピーとGibbsエネルギー | 正味量論に寄与する状態、親端点報告、温度・標準圧、回転対称数と電子縮退度 |
| `barrier` | 指定経路の電子障壁と調和零点補正後の障壁 | 分離端点、鞍点、両側の原子対応、理論水準 |

端点計算で得る0 K参照差は極小のエネルギーと零点補正から求めます。衝突における全内部エネルギー差の要求 `total_internal_state_difference` では、必要な内部自由度とその状態を別途確定します。計算可能な量、結果から判断する命題、外部モデルが必要な範囲はそれぞれの節を参照してください。[衝突条件とエネルギーの判断](reaction_judgment_matrix.md)

## 設計と担当

### 準備と実行

独立CLIはjobの原入力と相対参照を読み、設定実行は `requirements` から同じ完全要求を `compute.*` のproviderへ渡します。設定では計算法・構造・多重度などを `inputs` に指定します。`prepare_jobs` が具体的な科学入力と要求ごとの出力の対応を固定し、`execute_job` が実行します。Pythonの `reactgen_compute.resolver.resolve(operation, requests, inputs, out, resources=None, candidates=...)` はこの組合せで、APIの操作名は表の短名です。独立CLIの `prepare` は端点のjobファイルを出力します。

producerは量ごとの前提、科学入力、報告への変換を担当します。Psi4アダプターがエンジンを呼び出し、アーカイブ処理が入力・報告・参照専用snapshotを保存します。準位と熱補正の `endpoint_report` は計算に用いる親報告です。準備時にSHA-256へ束縛し、実行時に再照合します。設定実行の熱補正は、親報告の指定がなければ必要端点を同じモデルで共有計算します。相対ファイル参照と原本の検証は、使う計算が担当します。

### 原本と数値の受入

端点・電子準位・障壁は子プロセスで実行します。独立CLIでは `--timeout-s`、設定では `resources.timeout_s` で期限を指定し、既定は86400秒です。`execution.json` には実効設定、Python実体と実行環境、終了状態、所要時間を記録します。標準出力・標準エラーは原本として参照できます。時間切れや異常終了の部分snapshotは通常の自動採用の対象外です。一部の量まで計算できた正規の部分終了では、成功した量と原因を保管します。モデル範囲外、必要入力の不足、不正な入力、計算失敗を区別します。

計算モデルは単位・物理前提付きの計算を所有し、受入側は対象、定義、参照点、計算段階、元入力・報告と数値の整合を確認します。入力・報告・親報告・必要ログは役割とSHA-256で辿れます。既定の採用方針は審査済みの値です。明示の `use: checked_calculation` では対応モデルで原本との一致を確認できた値も候補に加え、元の記録資格を維持します。原本不足・非対応モデル・数値不一致は、該当量の理由と次の作業に反映します。[科学記録と原本の形式](registry_data_guide.md#出典と資格)・[採用要求の指定](output_reference.md#数値の採用要求)

## 実行方法

WSL/Linuxの検証環境は Python 3.11、Psi4 1.10.2、OptKing 0.5.0 です。以下のピンは検証したconda-forgeのバイナリ構成です。Psi4 1.10.2の検証では、未固定のEinsumsとLibXCで読み込み互換性の問題が発生しました。 [Psi4の配布方法](https://psi4.github.io/psi4docs/master/conda.html)

```bash
micromamba create -n reactgen-qc -c conda-forge python=3.11 psi4=1.10.2 optking=0.5.0 einsums=1.1.4 libxc-c=7.0.0
micromamba run -n reactgen-qc python -m pip install -e '.[structure]'
micromamba run -n reactgen-qc rgen-compute --help
```

分散補正を外部プログラムで評価する汎関数を使う場合は、その補正を利用できる環境にします。`wb97x-d3` は `dftd3` 1.7.0 を追加した構成で確認しました。

### 0 K端点

以下を `f2.yaml` として保存します。構造の座標単位を記載し、計算したい対象・量を指定します。

```yaml
model: {method: pbe0, basis: def2-tzvpd}
states:
  F2:
    atoms: [F, F]
    geometry: [[0, 0, -0.706], [0, 0, 0.706]]
    units: angstrom
    multiplicity: 1
    electronic_state: X 1Sigma_g+
  F:
    atoms: [F]
    geometry: [[0, 0, 0]]
    units: angstrom
    multiplicity: 2
    electronic_state: ground 2P scalar term
quantities:
  - {quantity: dissociation_energy_eV, reaction: 'F2 -> 2 F', process: dissociation}
```

```bash
micromamba run -n reactgen-qc rgen-compute endpoints f2.yaml --out work/f2 --threads 2
```

しきい値近傍で電子エネルギーの理論水準への依存を調べる場合は、端点ジョブの先頭に `electronic_model: {method: pbe0, basis: aug-cc-pVTZ}` のように追記できます。`model` で構造最適化と振動解析を行い、全寄与端点の最適化済み構造で `electronic_model` の電子エネルギーを単一点計算します。両段階で同じ調和零点補正を使います。各量の両段階が完了すると、同じ `snapshot.yaml` に段階別の値・設定・ログ参照を持つ未審査の記録を出します。指定した再計算が失敗した量は、確認できた基準計算の値と失敗理由を `report.json` に残し、スナップショットへの収録は両段階の完了時に限ります。 [構造・零点補正と単一点を組み合わせる計算法の例](https://pubmed.ncbi.nlm.nih.gov/17343441/)

分子の構造最適化で内部座標の生成・更新が破綻する場合、`optimization_coordinates: cartesian` を指定して直交座標で解けます。`redundant` も明示指定でき、省略時はOptKingの既定に従います。明示した設定は計算報告と出典に保存します。 [Psi4 OptKingの座標設定](https://psicode.org/psi4manual/1.10.x/optking.html)

端点を出力する前に、最適化・振動解析と単一点計算の両方で、参照行列式の `⟨S²⟩` が指定多重度の `S(S+1)` から0.05以内か確認します。外れた場合は観測値・設定・ログを報告に残し、その端点を必要とする量は未確定とします。軌道の安定性、電子状態の帰属、多配置性、基底収束は用途に応じて別に確認する項目です。 [Psi4の参照波動関数と安定性の説明](https://psi4.github.io/psi4docs/master/scf.html#stability-analysis)

`report.json` は計算した量、各状態のエネルギーと振動、使用条件、コピーした入力とエンジンログの参照を持ちます。計算できた量を `snapshot.yaml` へ未審査で出します。数値を利用する場合は原出力と適用を確認し、対象量を審査します。適格な同一量が複数あれば通常の採用指定を使います。 [数値の採用指定](output_reference.md#数値の採用要求)

未審査の端点差を解析に追加したときは、`rgen needs RESULT --detail` で対象の審査作業を、`rgen records RESULT --target REACTION_ID --quantity state_energy_difference_eV --detail` でその原記録を確認できます。審査では状態・量の定義・参照・設定の適用性を確認します。別手法や実測が同じ量を与える場合、数値の差が利用条件での判定を変えるかを確認します。判定が分かれた枝は、違いを生む設定や状態を特定し、対象に適した追加計算または独立の根拠で絞ります。比較した計算の幅はその設定で観察された感度です。 [反応エネルギー記録の定義](registry_data_guide.md#科学量の定義と反応エネルギー)・[理論熱化学の不確かさの評価](https://doi.org/10.1002/qua.24605)

`endpoints` では要求量の一部が求まらない場合も、各量の結果と理由を保存して終了コード1を返します。`barrier` は指定経路が未確定の場合に理由付きの報告を保存し、同じ終了コードを返します。入力不正や出力先への書込み失敗は終了コード2です。

反応の直接差には `quantity: delta_e_eV` と `reaction`、`process` を指定します。断熱イオン化・電子親和力は `quantity: ionization_energy_eV` または `electron_affinity_eV` と、対応する基底の `state`、`related_state` を指定します。多原子では正規状態IDに明示SMILESを付けて構造を指定します。核種を指定する端点は正規状態IDのSMILESと `mass_numbers` を一致させます。`electronic_state` は入力者が指定する帰属です。スカラー計算で分解していないスピン軌道準位は、比較する資料の定義を確認します。

絶対四面体立体配置と二重結合の E/Z は、初期座標と最適化後の座標を核種・結合接続で対応づけ、座標から再認識した配置を明示SMILESと照合します。構造や座標で立体配置が決まらない場合、別配置に緩和した場合、対応づけが一意の結論を与えない場合は、その端点を使いません。電離・付着・同一分子の準位間で端点を対応づける際にも、配置の対応を確認します。 [RDKitの立体指定](https://www.rdkit.org/docs/RDKit_Book.html)・[3D座標からの立体認識](https://www.rdkit.org/docs/source/rdkit.Chem.rdmolops.html#rdkit.Chem.rdmolops.AssignStereochemistryFrom3D)

構造を指定した計算値を反応の判定に使う場合は、解析入力の `structures` または明示反応でも同じ構造を指定します。例えばNF₃の断熱IEは、中性状態と陽イオンの両方にそれぞれのSMILESを指定します。[構造の入力](../README.md#入力)

中性分子の標準生成エンタルピーを計算する場合は `quantity: enthalpy_formation_eV`、`state`、`atomic_references` を指定します。原子ごとに `state`、`value`、`unit`、`status`、審査済みの `tier`、`review_scope: [enthalpy_formation_eV]`、`source`、共通の `formation_reference` を与え、同じジョブに中性原子の端点を含めます。共通の0 K気相参照は標準圧が全記録で未宣言の場合も使えます。原子の形成量を足した値から計算した (D_0) を引いて標準生成量を得ます。陰イオンの計算値を審査する場合は束縛を支持する独立根拠や拡散基底に対する感度を確認します。

同じ元素の核種が混在する場合も、組成だけに縮約せず `(元素, 質量数または未指定)` ごとに参照を照合します。必要な原子参照だけを使い、不足・重複・異なる共通参照は保留します。例えば`[H][2H]`と`[1H][2H]`は異なる入力で、核種未指定Hの資料を明示¹Hへ読み替えません。核種ごとの標準状態の自動探索・変換は行わず、利用者が同定済みの審査済み参照を与えます。[NISTの原子化サイクル](https://cccbdb.nist.gov/enthformationx.asp)・[ATcTのHD対象宣言](https://atct.anl.gov/Thermochemical%20Data/version%201.228/species/?species_number=1954)

式の反応物・生成物が既存の候補と一致する場合は `rgen ingest` と `rgen adopt` で保存できます。補助関係 `F2 -> 2 F` を、式 `e + F2 -> e + 2 F` のエネルギー評価に使う場合は、元の関係を `--evidence` へ指定します。 [記録の照合と保存](registry_data_guide.md#更新操作)

例として `f2-analysis.yaml` に次を保存し、`rgen analyze --input f2-analysis.yaml --evidence work/f2/snapshot.yaml --out work/analysis` を実行します。既存のRegistryも使う場合は `--evidence registry` を加えます。

```yaml
gases: [F2]
supplies: [e]
conditions:
  collision_energy_eV: 2
  collision_energy_frame: com
  projectile_state: e
  target_state: F2
reactions:
  - {equation: 'e + F2 -> e + 2 F', process: dissociation}
limits: {max_depth: 1, max_atoms: 2}
```

### 共通要求から端点ジョブを準備する

設定実行では、`requirements` の対象・量から必要な端点を準備します。次の設定は、FとF⁺の基底項を宣言し、HF/aug-cc-pVDZの端点差から断熱電離エネルギーを求める例です。モデルの値を参照するときは、電子項と参照条件を揃えます。

```yaml
case:
  gases: [F]
  screening: {families: [], layers: [state]}
  data_selection:
    quantities:
      ionization_energy_eV: {use: checked_calculation, mode: only, methods: [calculated]}
requirements:
  targets:
    fluorine_ie: {target: F, quantity: ionization_energy_eV, related_state: F+}
providers:
  - id: endpoints
    operation: compute.endpoints
    inputs:
      model: {method: hf, basis: aug-cc-pvdz}
      states:
        F: {atoms: [F], geometry: [[0, 0, 0]], units: bohr, multiplicity: 2, electronic_state: ground 2P}
        F+: {atoms: [F], geometry: [[0, 0, 0]], units: bohr, multiplicity: 3, electronic_state: ground 3P}
    resources: {threads: 1, memory: '1 GiB'}
output: {directory: fluorine_result}
```

`rgen run --config fluorine.yaml` で実行し、`rgen records fluorine_result --target F --quantity ionization_energy_eV --detail` で対象量の根拠を確認します。

独立CLIで端点jobの準備と実行を分ける場合は、同じ物理量を `requests.yaml` に指定します。

```yaml
requests:
  - {target: F, quantity: ionization_energy_eV, related_state: F+}
```

```bash
rgen-compute prepare requests.yaml --using using.yaml --out job.yaml
rgen-compute endpoints job.yaml --out work/endpoints
```

`using.yaml` には上の例の `inputs` と同じ階層の `model`、`states`、必要に応じて `electronic_model`、`optimization_coordinates` などを書きます。対象と量は `requests.yaml` が指定します。反応量では `reactions` に `equation` と `process` を宣言し、その反応の正規IDを `target` に使います。準備は同じモデルを使う寄与端点を共有します。IE/EAの相手を一意に同定できない場合は `related_state` が必要です。

prepareの出力は実行する宣言です。初期座標生成を指定したstateにはinitial_geometryを保持します。実際の原子と座標、生成条件は計算後のreport.jsonのgeometry_bohr・geometry_sourceから参照できます。

明示SMILESに `initial_geometry: {method: etkdgv3, seed: 42}`、多重度、電子状態を与えると初期座標を生成できます。既存の科学記録から構造を選ぶ場合はCaseの `structures` で `from: evidence` を指定します。生成は実行時に行い、seed、RDKit版、核種付き座標、記録由来の場合は元構造の参照を残します。これは初期配座の一つです。対象に応じて複数配座や既知構造を比較します。[ETKDG原著](https://doi.org/10.1021/acs.jcim.5b00654)・[構造資料の取得](data_sources.md#同定と存在根拠)

### 振動・回転準位

検証済みの端点アーカイブから、基底状態に対する準位差を取り出します。

```yaml
endpoint_report: work/f2/report.json
state: F2
vibrations:
  - {mode: v1, indices: [1]}
```

```bash
rgen-compute levels levels.yaml --out work/f2-levels
```

準位・熱補正のnative jobでは、`endpoint_report`に加えて任意の`endpoint_report_sha256`を指定できます。指定時は、実際に解釈する報告のバイト列がそのSHA-256と一致することを読込み時に確認します。共通resolverは準備済み親のSHA-256をこの入力へ必ず束縛し、熱補正のため親を生成する場合も、生成後に捕捉した同じ報告を各子計算に使います。

`indices` はアーカイブの `frequencies_cm` の1始まりの番号です。モード名は利用者が、原出力の振動モードや分光資料と照合して指定します。一量子の調和準位差は `h c ν̃` です。縮退成分としてまとめる場合はすべての番号と `mode_resolution_cm` を指定し、アーカイブ上で選択成分がその幅に収まり、未選択成分と分離することを確認します。この幅は数値の照合に使います。分光学的な帰属は利用者の審査に残ります。 [NISTの調和振動数と観測基本振動](https://cccbdb.nist.gov/vibnotesx.asp)

異核・中性・一重項の二原子分子で基底電子状態がΣと帰属されている場合、`rotation: {electronic_symmetry: sigma, J: [1, 2]}` を指定できます。保存した核質量と平衡核間距離から `E(J) − E(0) = ℏ²J(J+1)/(2μrₑ²)` を求めます。低いJでの近似を想定し、遠心ひずみ、振動による回転定数の変化、電子微細構造は別に扱います。 [H³⁵Clの分光定数](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7647010&Mask=FFFF)

`levels.json` に原アーカイブ、計算法、モード・核の指定と値を保存し、`snapshot.yaml` に未審査の `excitation_energy_eV` を出します。準位は基準段階の構造・核質量・振動数を使うため、基準段階が検証できれば追加の電子単一点計算が失敗した場合も求められます。解析に渡す際は、調べる準位を明示反応、供給、または既存資料の候補で指定します。照合済み・審査済みの値は、電子・イオン・中性粒子に共通する準位差計算で使います。

要求の受付と原記録の成分モデル判定は `stationary_models` の同じ規則を使います。番号付きの `vN=1` は一量子の調和成分、明示された `v=0, J≥1` の整数Jは平衡構造の剛体回転成分に対応し、表示上の励起分類には依存しません。回転成分に電子項・parity・結合方式などの追加帰属がある場合、このモデルで扱えない指定を捨てて受理せず、未指定のvも0へ補完しません。`harmonic_fundamental` と `rigid_rotor_at_equilibrium_geometry` の値・参照・原本を保持し、成分の値を実際の衝突の全内部エネルギー差へ昇格させません。

同じ準位に審査済みの実測と計算があり、値が一致しない場合は、用途に適した出典を `data_selection` で明示できます。未審査の計算値は、既存の審査済み資料を使った判定に影響しません。 [数値の採用指定](output_reference.md#数値の採用要求)

### 分子の電子準位

`rgen-compute electronic JOB.yaml --out DIR --threads 2` は、同定済みの中性分子の閉殻一重項基底と、帰属済みの最低三重項の間の断熱準位差を計算します。両端を個別に構造緩和し、電子エネルギー差に調和零点エネルギー差を加えます。原子順・核種・結合構造、振動解析による極小、参照波動関数のスピン期待値を照合します。空間対称性・最低三重項の帰属は入力側の前提です。結果には `electronic.json` と、成立時に未審査の準位記録を出します。 [Psi4のスピン診断](https://psicode.org/psi4manual/1.10.x/scf.html)

設定実行の準備、直接計算の入力、原本受入は同じモデル適用域を使います。原子・荷電粒子などのモデル外対象は`not_supported`、端点の同定不足は`identity_unresolved`、必要な計算設定の不足は`needs_input`として区別します。一重項基底を前提とするため電子数は偶数である必要があり、多重度の明示だけで奇数電子分子を通しません。電子状態によってLewis表現の結合次数や形式電荷は変わり得ますが、端点の核系・核種の対応は保持する必要があります。準備ジョブの作成は、座標検証・エンジン実行・極小やスピンの検査が完了したことを意味しません。[Psi4の電荷と多重度](https://psicode.org/psi4manual/1.10.x/psithonmol.html#charge-multiplicity)

```yaml
model: {method: b3lyp, basis: def2-tzvp}
ground:
  state: 'SiH2@ground;structure=smiles:[SiH2]'
  atoms: [Si, H, H]
  geometry: [[0, 0, 0], [1.22, 0, 1.07], [-1.22, 0, 1.07]]
  units: angstrom
  multiplicity: 1
  electronic_state: X 1A1
lowest_triplet:
  state: 'SiH2@a3B1;structure=smiles:[SiH2]'
  atoms: [Si, H, H]
  geometry: [[0, 0, 0], [1.22, 0, 1.24], [-1.22, 0, 1.24]]
  units: angstrom
  multiplicity: 3
  electronic_state: a 3B1
```

SiH₂では、同じ電子状態と0 K参照を揃え、分光値 **0.94 ± 0.01 eV** と比較します。計算法・基底を変えた差は、その設定でのモデル感度として保存し、実験的不確かさと区別します。採用前に、目的の衝突エネルギー条件で必要な精度を確認します。原子・原子イオンの準位には評価済みASDの明示行を使えます。 [SiH₂の分光原著](https://pubs.rsc.org/en/content/articlelanding/2025/cp/d5cp00558b)・[ASDの取得手順](data_sources.md#原子準位熱化学物性)

同じコマンドで、帰属が得られている中性異核二原子分子の閉殻一重項基底から最低一重項Πへの断熱準位差を計算できます。`lowest_singlet_pi` を選び、両状態の結合距離の初期値と `bond_step_angstrom` を指定します。基底はCCSD、上位状態はEOM-CCSDを使います。原子核を結ぶ方向に沿った5点で極小を挟むこと、上位状態ではC₂ᵥのB₁・B₂に対応する成分が一致し、各サンプルの次のB₁根と分離することを確認します。局所曲率と換算質量から調和零点補正を求めます。外側の点から求めた近似値も保存します。 [Psi4のEOM-CCSD](https://psicode.org/psi4manual/1.10.x/cc.html)

```yaml
model: {method: eom-ccsd, basis: cc-pvtz}
bond_step_angstrom: 0.04
ground:
  state: 'CO@ground;structure=smiles:[12C-]#[16O+]'
  atoms: [C, O]
  mass_numbers: [12, 16]
  geometry: [[0, 0, 0], [0, 0, 1.132]]
  units: angstrom
  multiplicity: 1
  electronic_state: X 1Sigma+
lowest_singlet_pi:
  state: 'CO@a1Pi;structure=smiles:[12C-]#[16O+]'
  atoms: [C, O]
  mass_numbers: [12, 16]
  geometry: [[0, 0, 0], [0, 0, 1.240]]
  units: angstrom
  multiplicity: 1
  electronic_state: A 1Pi
```

```bash
micromamba run -n reactgen-qc rgen-compute electronic co.yaml --out work/co --threads 1 --memory "2 GiB"
```

収束しなかったサンプルは原ログと未確定の報告を保持し、そのエネルギーから準位差を採用しません。スレッド数等の実行設定も原本から確認できます。

¹²C¹⁶Oの高分解能分光の有効Hamiltonian fitによるA¹Π(v=0)の項原点 `T_v` は **64746.762(4) cm⁻¹（約8.028 eV）** です。`T_v` は原著の分子定数規約に属するため、ここで計算するscalar・調和断熱差とは独立の規模比較に使います。電子差・零点差とその合計を実行結果から比較し、定義の異なる量を実験精度での同量一致へ読み替えません。電子項の帰属と単一参照模型の適用性は事前に確認します。接近した同対称性状態、多配置性が強い開殻一重項、スピン–軌道成分は対象ごとの分光資料で補えます。 [COの高分解能分光](https://doi.org/10.1080/00268976.2013.793889)

### 有限温度の気相熱化学

同じ端点アーカイブから指定温度・標準圧の反応熱と標準Gibbsエネルギーを求めます。次を `thermal.yaml` として `f2.yaml` と同じディレクトリに置きます。`states` は正味量論に残る端点を指定します。端点計算と熱化学計算は同じ状態名の規則を使い、`F`の短縮名やエスケープ前のSMILES表記も受け付けます。正規化後に同じ状態となるキーの重複は拒否します。この例のF原子はスカラーの²P項で、電子縮退度は6です。スピン軌道を分解した²P₃/₂端点なら縮退度は4ですが、端点エネルギーもその準位に対応させます。近接した電子準位の温度依存人口を扱う場合、単一の固定縮退度による熱補正の適用範囲を確認します。[NISTのF準位](https://physics.nist.gov/PhysRefData/Handbook/Tables/fluorinetable5.htm)

```yaml
endpoint_report: work/f2/report.json
equation: 'F2 -> 2 F'
process: dissociation
temperature_K: 298.15
standard_pressure_Pa: 100000
states:
  F@ground: {symmetry_number: 1, electronic_degeneracy: 6}
  F2@ground: {symmetry_number: 2, electronic_degeneracy: 1}
```

```bash
rgen-compute thermal thermal.yaml --out work/f2-thermal
```

`thermal.json` には端点差、有限温度の反応量、熱補正、元アーカイブの参照・ハッシュ・電子計算の設定が入ります。既定の `endpoint_stage: requested` は端点ジョブが要求した段階を全寄与状態に使います。追加段階が失敗していて基準値で計算する場合は `endpoint_stage: baseline` を指定します。実際に使用した段階は `endpoint_report.calculation_stage` に残ります。読込みでは、選んだ段階で正味量論に寄与する状態のログと電子エネルギー・振動数・合計値の整合を確認します。対象は自由電子や第三体を含まない理想気体の熱化学量です。

`snapshot.yaml` には、入力した式の向きで、温度と標準圧を付けたΔH°・ΔG°が入ります。通常解析の特定の枝に採用する量は、計算入力の `process` にその枝と同じ過程名を指定します。同じ式に複数の条件や資料があるときは、それぞれの値を保持します。

runの標準ΔH°／ΔG°要求は、同定済み反応の過程・安定化条件とCaseの温度・標準圧をthermal resolverへ渡し、同じ対象を報告・snapshotへ保持します。回転対称数・電子縮退度等は各状態の物理入力に指定します。親端点がなければ、正味量論へ寄与する状態を`archive_states`へ明示し、`quantities: []`の端点ジョブで同じモデルのアーカイブを共有計算します。これは熱補正の前提を用意する操作で、代わりのΔE要求や未要求の0 K反応量を作りません。各状態の成功・失敗と原ログを残し、必要な状態が揃った熱量だけを計算します。自由電子・第三体・表面・未同定状態などのモデル境界は保持し、指定点の計算値から温度範囲全体の利用を保証しません。

標準反応量は正の分数量論も受け付け、`H2 -> 2 H`と`0.5 H2 -> H`は同じ状態・温度・標準圧ならH/Gとも2対1です。0 K端点差の独立要求が持つ整数量論の条件を、熱補正の準備へ流用しません。低位の独立thermal CLIは上記の親アーカイブを指定するjobを使い、同じ標準反応量を返します。

同じ反応・温度・標準圧の熱化学ジョブはΔH°とΔG°を一度に返します。各量・作業区分の行に同じ入力項目が表示されても、独立した計算件数として数えません。

回転には古典剛体回転子の高温近似を使います。線形分子で温度が回転特性温度以下の場合、非線形分子で温度が三主軸の回転特性温度の平均以下の場合は、その状態を示して終了コード1を返します。平均は最大特性温度の下限です。低温の離散準位や核スピン異性体の寄与が必要な場合は、それらを扱うモデルを使います。 [回転分配関数の高温展開](https://ocw.mit.edu/courses/10-40-chemical-engineering-thermodynamics-fall-2003/b50ddddbc5f60b837b06d608428a017b_lecture23notes.pdf)

### 指定経路の障壁

端点と同じ `model` と `states` に、原子順を固定した `saddle` と反応の対応表を加え、`rgen-compute barrier JOB.yaml --out DIR --threads 2` を実行します。`saddle` は `atoms`、`geometry`、`units`、`charge`、`multiplicity` と必要な核種を指定します。`reaction.reactants` と `reaction.products` は、それぞれ `{state: 状態ID, atoms: [鞍点での1始まり原子番号]}` の配列です。各側で全原子を一度ずつ使い、配列の順を各端点の原子順に合わせます。`irc_points` は片側の計算点数です。

`barrier.json` は鞍点、両方向IRCの照合、障壁の基準と値または未確定の理由を持ちます。OptKingの受理点で、両方向の出発構造とエネルギーが同じ鞍点と一致し、最初の質量加重変位が互いに反対の半空間を向くことを確認します。そのうえで各方向が対応する端点に至った場合、指定経路の障壁を出します。照合に使う数値と許容差は結果から確認できます。[OptKingのIRC](https://psicode.org/psi4manual/1.10.x/optking.html)

原子対応を固定した端点の重ね合わせは`reactgen.geometry`で計算時と保存原本の再検査に共有します。平行移動と正回転だけを許し、反射・原子の置換・長さの拡縮を同一構造へ吸収しません。四元数による最小二乗回転を使い、独立な行列SVD実装との一致を検証しています。`endpoint_matching`には使用した共有結合半径・取得元と版を残し、再読込み時も同じ端点分離の条件を確認します。原本の再検査でも同じendpoint_matchingの宣言を必要とします。[Hornの一次論文](https://people.csail.mit.edu/bkph/papers/Absolute_Orientation_Scanned.pdf)

両側の物理状態・量論を反応式で区別できる場合は `snapshot.yaml` に正逆の障壁を出します。各方向の分離反応物を基準とし、電子エネルギー差と調和零点補正後の差を別の量として保持します。同じ状態と個数を持つ両端の原子交換は、設定実行の量要求で `not_supported` を返します。次のH＋H₂例のような原子対応ごとの経路は、独立計算の `barrier.json` で確認できます。 [IUPACのArrhenius活性化エネルギーの定義](https://goldbook.iupac.org/terms/view/A00102)

原子対応の最小例はH原子とH₂の交換です。次を `h3.yaml` として保存します。前後で組成は同じですが、H₂を作る原子番号が変わります。

```yaml
model: {method: hf, basis: cc-pvdz}
states:
  H: {atoms: [H], geometry: [[0, 0, 0]], units: angstrom, multiplicity: 2, electronic_state: ground doublet}
  H2: {atoms: [H, H], geometry: [[0, 0, -0.37], [0, 0, 0.37]], units: angstrom, multiplicity: 1, electronic_state: X singlet}
saddle:
  atoms: [H, H, H]
  geometry: [[0, 0, -0.92], [0, 0, 0], [0, 0, 0.92]]
  units: angstrom
  charge: 0
  multiplicity: 2
reaction:
  reactants: [{state: H2, atoms: [1, 2]}, {state: H, atoms: [3]}]
  products: [{state: H2, atoms: [2, 3]}, {state: H, atoms: [1]}]
irc_points: 15
```

```bash
micromamba run -n reactgen-qc rgen-compute barrier h3.yaml --out work/h3 --threads 2
```

### 通常の反応結果で確認する

準位・熱化学・障壁の `snapshot.yaml` は、他の科学資料と同様に `rgen analyze --input CASE.yaml --evidence SNAPSHOT.yaml --out RESULT` で指定できます。計算スナップショットは参照専用です。熱化学・障壁の資料は、参加状態・相・量論・反応方向・過程・安定化が一致する既存の反応枝に対応します。粒子の相殺で同じ正味式になる衝突には流用しません。対象候補が自動生成されない場合は、反応式を入力へ明記します。

結果に一致する熱化学・障壁は `reaction_quantities.csv` とネットワークの反応詳細で参照できます。同じ反応枝・向きで指定温度と標準圧に適用できる審査済みの標準熱化学量は、通常解析の `delta_h_standard_eV` または `delta_g_eV` に接続します。条件が揃わない量は原記録として参照でき、障壁は指定経路の参考量として保持します。`rgen records RESULT --target REACTION_ID --quantity delta_g_eV --detail` で参照条件と原記録を確認できます。 [公開出力仕様](output_reference.md#補助表図)

過程を指定しない`rgen-compute barrier`のスナップショットは、過程未割当です。過程を持つ枝と式が一致する場合、直接読み込んだ障壁は関連資料として `rgen records RESULT --target REACTION_ID --quantity zero_point_corrected_barrier_eV --detail` で確認できます。枝へ割り当てるには、`rgen ingest` で対象の枝に照合し、`rgen adopt` で原本とともに保存します。数値利用は独立した審査、または対応原本を再構成できる値への明示 `use: checked_calculation` で指定します。照合・保存だけで審査状態は変えません。逆方向の候補が結果にない場合、その方向の障壁は照合待ちに残ります。 [記録の照合と保存](registry_data_guide.md#更新操作)

設定実行の`compute.barrier`では要求先の反応が既知なので、同じ過程・安定化条件を明示計算入力へ渡し、その向きの報告・snapshotにも保持します。原本の数値再構成を満たし、明示checked_calculationを指定した量は、手動ingestを挟まずその枝の必要量を満たせます。逆向きの式へ同じ過程名を推測して付けません。独立CLIでも過程を指定する場合は、jobの`process`と必要な`stabilization`を明示します。過程を指定しない報告は関連資料として扱います。

## 検証

通常の品質入口では、モデルの数値、原本との照合、量の採用、保存と表示までの境界を既存テストで確認します。実エンジンでの確認は、版、入力、理論水準、対象、原出力、所要時間を伴う作業記録で範囲を示します。[品質確認](quality.md)・[変更時の検証](../AGENTS.md#検証と変更の完了)

開発時にはPsi4でF/F⁺の端点と補完資料への再読込み、H₂の熱補正と親報告の参照、H＋H₂の指定経路と原子対応を確認しました。確認した範囲は、非同梱の作業記録 `work/retirement-review-20261130/README.md` から各実行に辿れます。本文のF₂、SiH₂、COは、入力と計算モデルの使い方を説明する例です。その値を採用する場合は、実際に使った理論水準・対象・参照条件と原出力を確認します。手法変更に対する感度と、実測の不確かさはそれぞれ評価します。

## 量の境界

原子・線形・非線形の回転自由度は`reactgen.thermo.molecular_motion`が座標から決め、振動数数を`3N−3−r`へ照合します。Psi4出力、保存原本の検証、RRHOが共用し、振動数数から形状を逆算しません。幾何から自由度を求める方針は[Psi4 v1.10の振動解析](https://github.com/psi4/psi4/blob/v1.10/psi4/driver/qcdb/vib.py)と[回転子の実装](https://github.com/psi4/psi4/blob/v1.10/psi4/src/psi4/libmints/molecule.cc)に沿います。

線形性は最長核間距離に対する最大横ずれ比で比較します。`≤1e-8`を数値的線形、`≥1e-6`を非線形とし、中間は近線形の数値境界として受入を保留します。これは本実装の数値受入精度であり、文献から引用した普遍的な物理閾値ではありません。平行移動・回転・長さ単位・核種によらない分類を確認しています。極小・鞍点で必要な振動の符号条件は各producerが所有します。

- **端点差**は同定済みの始終状態の符号付き差です。同一の状態・核種・理論水準を用い、0 Kのエネルギー関係として既存の `delta_e_eV` へ渡します。基底断熱IE・EAには、中性種と対応するイオンを使います。固定構造の励起根、共鳴、スピン軌道分裂の帰属には各量の根拠が必要です。 [NISTのイオン熱化学](https://webbook.nist.gov/chemistry/ion/)・[NIST ASD](https://www.nist.gov/pml/atomic-spectra-database)
- **準位差**は同じ気相種の基底を参照します。分光値と計算の近似値は由来と帰属を保持します。計算値や 0–0 帯起源は、対応する状態とエネルギー基準で使います。個別の振動・回転・微細構造準位にはその準位の根拠を使い、多配置性が重要な開殻一重項には適合する分光資料を使います。電子励起・段階電離・消光・Penning電離の収支で使う基底からの差は、垂直励起、熱反応量、遷移確率と定義を区別します。[励起状態と集約の設計原則](core_design.md#励起状態と集約の設計原則) [NIST ASDの準位記載](https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) [ExoMol分光準位の取得](data_sources.md#原子準位熱化学物性)
- **熱化学**の `thermal.json` は指定条件の標準反応量です。標準生成量を出すには、元素の標準状態または既知の形成量を参照した熱化学サイクルが必要です。現行の参照生成量差、NASA7、衝突端点差は個別の量として使います。RRHOを使う際は低周波・内部回転・電子準位の寄与と、理想気体・剛体回転子近似の適用範囲を確認します。 [ATcT API](https://atct.anl.gov/API%20Calls/)・[Psi4の熱化学定義](https://psicode.org/psi4manual/1.10.x/thermo.html)・[理想気体RRHO](https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html)
- **障壁**の `barrier.json` は同定した一経路についての報告です。同じ鞍点で 前進障壁−逆進障壁 = 端点差を確認します。分離端点からの障壁、入口錯体からの障壁、衝突の閾値、Arrhenius係数の `Ea` にはそれぞれの定義を使います。状態間の非断熱結合や別経路、共鳴と散乱確率には独自の物理量と計算が必要です。 [OptKingの設定](https://psi4.github.io/psi4docs/master/optking.html)

## 出典と運用

同じ対象・量・参照で比較できる場合、採用と代替を元記録の `record_ref` で追跡します。資料ごとの不確かさ、手法変更への感度、計算の丸めは別の意味を持ちます。独立な値として集約できるかは共通の参照・入力・データ系列を確認します。計算出力を利用する場合、エンジンと入力、出力のハッシュを含む原計算アーカイブを出典とともに保管します。 [出典と採用指定](output_reference.md#数値の採用要求)

新規の計算記録は `calculation_assets` に元の入力・報告・必要なログのパスとSHA-256を持ちます。準位と有限温度量の出力は、参照した親報告と計算段階の原本も保管します。取り込みと採用は参照を検証して保存先で管理し、元宣言と記録IDを維持します。通常解析で原本を確認できない場合、該当する記録は理由付きの参考資料になり、他の証拠を使った解析は続行できます。 [原本の保管と採用](registry_data_guide.md#出典と資格)

計算の起動は明示providerまたは独立ジョブで指定します。通常の読込み・評価・表示は重い計算を起動しません。補った量は `rgen needs`、判定CSV、`rgen records`、経路図で確認できます。`conditioned` は指定条件に対する反証を使い、未確定枝を保持します。 [結果と経路](../README.md#結果と経路)
