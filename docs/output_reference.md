# 公開仕様　保存結果・照会・引渡し

モデルで使う反応と物性を選ぶには、探索した範囲、各反応の判定、実際に採用した量の条件を確認します。`run.yaml` は何を実行したか、`result.yaml` は何が判定できたか、`delivery.yaml` は受領者が利用できる反応と量を示します。[入力設定](input_reference.md)・[導入と弾性散乱例](../README.txt)

| ファイル | 役割と現行形式 |
|---|---|
| `result.yaml` | 全候補の科学判定・完全要求ごとの量評価・設定実行時の納品判断。schema 20。[正規結果](#正規結果)・[公開schema](../src/reactgen/result.schema.yaml) |
| `run.yaml` | `run` で試みた操作、成果物参照、実行全体の完了状況。形式7。[実行記録](#実行記録) |
| `delivery.yaml` | `export` で作る受領者用の反応・量・出典・数表参照。形式 `reactgen-delivery/5`。[引渡し](#反応セットと科学量の引渡し) |
| `snapshot.yaml` | 科学記録の共通入力、または取得・計算の成果。version 3。[入力形式](registry_data_guide.md#snapshotの入力例) |

| 調べたいこと | 参照する節 |
|---|---|
| モデルに渡す枝と条件を確認する | [引渡しと受領側での検証](#反応セットと科学量の引渡し)・[整合したΔH°・ΔG°](#標準反応エンタルピーとギブズエネルギーの組) |
| 保存した実行を開く | [正規結果の構造](#正規結果)・[操作と終了状態](#実行記録) |
| 反応を採用・保留した理由を調べる | [完全要求と納品](#完全要求と納品の保存)・[判定と数値利用](#判定と数値利用)・[ラベルと不足率](#ラベルと不足率) |
| 個別反応や経路を見る | [衝突区分別の表](#衝突区分ごとの出力)・[単体図とHTML](#単体図とオフラインhtml)・[記録と必要作業の照会](#記録と必要作業の照会) |
| 解析時の物理条件・数値の根拠を調べる | [衝突と到達性](#計算と経路)・[熱化学値と出典](#熱化学値と出典) |

![正規結果 candidates/result.yaml を中央に置き、左から入る設定・資料・計算記録と、下に分岐する確認用CSVおよびモデル用ファイル](figures/07_record_flow/07_record_flow.svg)

中央の正規結果は、状態・反応の候補、判定、完全要求ごとの量、納品判断を一つにまとめます。下段の左は確認用の表で、段ごとの判定は `candidates/judgments/`、採否の理由は `selection.csv`、採用式は `delivered/reactions.csv` にあります。右は `export` が作る受領者用のディレクトリで、選んだ反応・量・出典と参照する数表を `delivery.yaml` から辿れます。

`view`・`records`・`needs` は、正規結果とそのディレクトリ、または実行記録とそのディレクトリから照会できます。ディレクトリ指定では直下の `result.yaml` または `run.yaml` の一方を読みます。実行記録経由なら `artifacts.result` の相対パスとSHA-256を照合し、操作の実績や出力状況も確認できます。旧形式から現行の納品物を作るには、元の設定・資料・計算条件で新しいディレクトリに実行します。

## 正規結果

まず `input` と `metadata.generation` で対象範囲を確認し、必要な状態・反応の判定または `quantity_results` を読みます。設定実行の反応採否は `delivery` にあります。

| キー | 読み取る内容 |
|---|---|
| `input` | 正規化したガス、供給、条件、構造・反応の明示指定、表面、探索上限、判定の選択、数値の採用方針 |
| `metadata` | `schema_version`、`generator_version`、`evidence_snapshot_hash`、実供給 `supply_state_ids`、実行した探索と、対象の照合に使った情報 |
| `states` と `reactions` | 状態・反応の全候補と、その証拠、実行した判定。量の値は `quantity_results` を参照 |
| `quantity_results` | 対象・定義・条件・参照を含む完全要求ごとの量評価 |
| `delivery` | 設定実行の採否、保留、必要な量、人口表現、完了。直接解析では省略 |
| `scientific_records` と `calculation_reports` | 候補外の引用記録や他反応の関係量、数値利用に必要な原計算報告。候補外の状態には `calculation_target` を保持 |
| `pathways` | 実供給と条件から求めた到達性、生成枝、除外・未確定の保存判定参照 |
| `summary` | 候補・判定・量評価の集計 |

### 探索範囲と判定の選択

`input.limits` が探索上限、`input.screening.families` と `processes` が探索する衝突区分と過程です。過程名は全衝突区分に対する名前か `family:process` で指定します。`neutral:energy_relaxation` は中性の `elastic`・`v_t_relaxation`・`r_t_relaxation` の選択名です。イオン・中性の重粒子衝突における `ion_pair_formation` の枝は、対応する衝突区分の `collision_induced_dissociation` でも選べます。複数名で選べる枝の正規IDは一つです。[電子弾性散乱を選ぶ入力例](../cases/elastic/config.yaml)・[過程の適用範囲](reaction_judgment_matrix.md)

`metadata.generation` の `complete` と `completion` は選択した有限範囲の探索結果です。`stop_reason`、`trials`、`unexpanded`、`gaps` は停止理由、試行数、上限で未展開の対象、依存情報や表現の不足を示します。深さ上限は機械生成・資料由来・明示式に共通し、実際に未登録となる新規枝がある場合に打切りを記録します。選択した過程を機械生成も入力チャネルも供給できない場合は `gaps` の `operation: selected_process` に残ります。`input_scope` の `atom / diatomic / central_ligand / formula_only` は式の表現範囲です。[候補の生成と探索上限](../src/reactgen/generate.py)

`limits.expand_unresolved_states: false` は、機械生成の気相重粒子の入口を明示供給と `identity_scope: state` かつ `state.scope: level/term` の状態に限ります。集約を含む生成物や、登録済み粒子を使う明示式・資料由来チャネルは保持します。範囲選択は `input.limits`、上限到達は `metadata.generation` で確認します。

`input.screening.layers` は実行した選択段の順序です。元素・電荷の保存、状態表現、式・過程の整合は常時検査し、省いた選択段は欠測件数に入りません。[判定段と既定値](input_reference.md#判定レイヤー別の入力)

明示式を指定した場合、`input.reactions[]` に `equation`、`process`、任意の `stabilization` を保存します。式だけで宣言した粒子は供給に加わりません。反応物が探索で揃い、収支と宣言過程に反証がない枝は、上限内で生成物を展開します。個別点検だけの枝も保持するため、結果の全件数は探索上限を超える場合があります。探索した枝の `depth` は、全反応物の初到達深さの最大値に1を加えた値です。点検だけの枝と、そこで初めて現れた状態の `depth` は0なので、実供給は `metadata.supply_state_ids` から判断します。[経路の照会](#計算と経路)

### 状態・反応・証拠の参照

状態の `id`、`composition`、`charge`、`phase`、`structure`、`identity_scope` と `state` が物理対象を表します。`state` は内部状態の `kind`、`scope`、`label` と該当する寿命制約を保持します。`classes`、`origin`、`depth`、`introduced_by` は生成の情報で、`state_axes` は表示用です。集約の `members` は確認できた構成準位、`complete_membership_record` は全構成の根拠です。式には反応物・生成物の状態IDと正の化学量論数を持ちます。反応の `family`、`process`、`third_body`、`surface`、`stabilization` と `transformation` から対象枝を辿ります。[状態と反応の記入方法](registry_data_guide.md#対象と反応)

| キー | 追跡できる対応 |
|---|---|
| `metadata.reaction_aliases` と `metadata.reaction_declarations` | 同じ物理チャネルと確定した元反応IDから正規IDへの対応、原反応と参加状態の `state_aliases`。役割が確定した変換を `transformation`、同じ式の別解釈を `alternatives` に保持 |
| `metadata.input_structure_bindings` | `structures` の入力と、確認した `state`・`smiles`・必要な `record_refs` の対応 |
| `metadata.molecular_source_bindings` | 資料ごとの `record-ref` と物理対象の対応。決定は `bound`（対応先 `target`）、`unbound`、または `unresolved`（`graph_unavailable`） |
| `metadata.charge_pair_correspondences` | IE・EAで実際に考慮した気相基底の電荷段対応。完全要求別の `request` と `correspondence`。区分は `ordinary / named / unresolved` |
| `metadata.model_state_definitions` と `metadata.verified_state_aliases` | 独立した候補状態の定義、確認済みの状態名から正規構造付きIDへの対応 |
| `metadata.backends` | 解析時に実際に使った任意backendの版。現行のキーは `rdkit` |

状態IDの例は `Ar@ground`、`Ar+@ground`、`Ar^2+@ground` です。名前の準位表記（例 `Ar(1s5)`）と `式@状態`（例 `Ar@1s5`）はそれぞれ単独で使います。両方を連結した指定や `@` の直後が空の状態名は入力エラーです。照会や再解析時の指定には正規結果の完全IDを使います。検証済みの別状態名を `view --target`・`--seed` および `records --target` に使えます。再解析で端点が統合された反応の指定は新しい `reactions.csv` のIDに従います。

科学記録の参照は `record_id` と原宣言を区別する `record_ref` を持ちます。`states[].evidence.records` は評価に渡した照合記録、`related_records` は同組成・電荷等の関連資料です。候補外の記録は `scientific_records`、計算参照状態は `metadata.calculation_reference_state_ids` から辿れます。証拠の照合結果は資料の審査資格と独立です。構造対応の未確定は再読込みで保持し、結論を更新する場合は再解析します。[照合・原宣言の形式](registry_data_guide.md)・[保存結果の整合](#保存結果の整合)

個別状態の `electronic_state_assignment` は採用した項を `electronic_state`、項から確定したスピン多重度を `multiplicity` に返します。個別の原子準位で全電子角運動量も確定した場合は、`j` に 0、0.5、1 などの数値が入ります。この量の原資料ごとの表記は `rgen records RUN --target STATE --quantity electronic_state_assignment --detail` で確認できます。納品時には採用出典の項・J・パリティを付け、`read_delivery` が対象、帰属の審査範囲、保存した項・多重度・J の整合を照合します。[帰属と審査条件](registry_data_guide.md#overlayに置く状態記録)

## 実行記録

設定実行の入口は `run.yaml` です。`inputs/config.yaml` は使った設定のコピー、`candidates/result.yaml` は科学的な正規結果です。前者で依頼の内容、後者で判定と採否を確認できます。図・DNT等の公開状況やジョブの試行は実行記録に残ります。

### 補完操作と実行記録

実行記録の `assessment_methods` は指定方法と対象要求の対応、`providers` と `preparation` はジョブの実績と準備不足を記録します。`operation_activity` は操作単位の状況です。`no_matching_request` は対応する要求が0件、`already_available` は既存資料で充足、`attempted` はジョブを試みたことを示します。準備不足と実行が混在すれば `blocked`・`jobs` の両方に計上します。同じジョブを共用した操作があるときは `providers` の件数が実行ジョブ数です。

| `run.yaml` の欄 | 保存するもの |
|---|---|
| `format`・`config`・`inputs` | 形式7、設定と物理入力の原本参照・SHA-256 |
| `evidence`・`evidence_inputs` | 指定した資料のパスと、実際に読んだファイルのpath・SHA-256。初終の資料指紋は `initial_evidence_fingerprint / final_evidence_fingerprint` |
| `providers[].job` | 実行時の `operation / payload / resources / coverage`。`coverage[]` に当時の完全要求 `request`、出力位置 `output`、要求ごとの科学入力ID `input` を保持。後から同じ結果を利用した操作は `providers[].provider_requests` と操作別の `coverage` で確認できます。 |
| `assessment_methods` | 量ごとの設定、対象、採用規則、実際に対応した完全要求キー。対象段に該当量がなければ `no_matching_stage_quantity`。一つの熱計算で複数の指定を処理した場合は `providers[].provider_requests` で各指定の要求を追跡できます。 |
| `coverage[provider][request_key]` | providerと完全要求キーから、実行済みの `request / job / output` と、その操作で実行を要求したかを示す `required` |
| `preparation` | 現在の完全要求に対する未解決の準備作業。一般補完の対象外は含めず、明示した段の方法が不適用だった場合は `not_supported` と理由を表示 |
| `artifacts.result` と `artifacts.supplement` | 正規結果と、実行中に導入した資料がある場合の `evidence-supplement.yaml`。いずれも実行内の相対パス・SHA-256 |
| `persistence`・`completion`・`status` | 永続保存の処理と、必要量・採否・納品・探索・永続保存・強制providerごとの完了。実行全体の状態は `running / complete / incomplete / failed` |

同じ入力・資源の計算を複数操作で共有した場合も、`providers[].provider_requests` から各操作と要求量を辿れます。熱計算と端点計算の一括ジョブでは、各要求に対応する出力位置も保存します。原本や入力が変われば改めて準備し、対象量に対応する宣言を資料として導入した後に科学評価を更新します。

取得jobの `payload.local_inputs` には指定原本のパスと実際に消費する相対パス・SHA-256の集合を保存します。対応する `acquisition.yaml` と参照HTTP原本も照合します。準備した内容と実行時の内容が変われば再準備が必要です。実行時に使った宣言は `payload.inputs` と原本の参照から確認します。同じ資料で再解析するには初期資料を同じ内容で用意し、資料を導入した実行では補完snapshotを明示します。[取得の実行と保存](data_sources.md)

`coverage` は操作と要求の対応を表し、失敗した試行も記録します。各試行の `request` は要求、`identified_target` は取得宣言が指す状態、`output` と `records` は出力位置とsnapshot内の原宣言（0始まり）です。宣言の生成は `providers[].attempts[].status`（`produced / not_found / not_supported / failed / identity_unresolved / needs_input`）と `records` で、量としての採用は `quantity_results` で確認します。

manifestを渡した `needs` は、実行全体の完了状態を `run.status`、準備段階の不足を `run.preparation`、指定した操作の失敗と判定段で該当量がなかった指定を `run.operation_issues` に表示します。例えばDB資料で反応の納品条件を満たしても、同時に指定した計算が失敗した場合は、段・操作・対象量と保存された失敗理由が読めます。絞り込み時は選択した完全要求と依存先に対応する操作が対象です。操作の成否は科学量の不足率に算入しません。Pythonでは `export.read_artifact` の `payload` と `run` を `needs.build(artifact.payload, run=artifact.run)` に渡します。

### 計算報告と完了

計算の実効threads・memory・timeoutと終了状態は `execution.json`、標準出力と標準エラーは別原本へ保存します。`requested_python` は指定したPython、`runtime` は実workerが記録した実行環境です。時間切れなどで途中結果がある場合は `partial_snapshot` で区別します。計算方法、engineを起動しない還元、既定の実行資源、終了時の受入条件は[計算の正本](computation_design.md)を参照してください。

`use: checked_calculation` で数値を利用した場合は `numerical_use` にその方針を残し、元記録の資格を保ちます。`calculation_reports` は必要な検証済み原文をSHA-256で引くmappingです。報告原文にはJSONとYAML入力があるので、直接扱う場合はハッシュを確認して形式を判別します。保存結果の読込みは保存した内容で対象・量・入力・モデルとの対応を検証します。[量ごとの計算受入条件](computation_design.md)

| 終了コード | `analyze`・`run` の意味 |
|---|---|
| 0 | 選択した探索範囲が完了。 `run` では宣言した必要量・採否・納品と、該当する永続保存・強制実行も完了 |
| 1 | 上限・必要量・採否等による通常の未完了、または正規結果保存後の補助出力のI/O失敗。後者は保存した正規結果のパスを表示 |
| 2 | 入力・形式・実行・protocolのエラー、または正規結果が保存できなかった失敗 |

## 完全要求と納品の保存

`quantity_results[DataRequest.key]` は、正規化した対象・量・定義・関連状態・条件・参照の組に対する一つの結果です。Caseの条件のうち、その量が消費する欄を完全要求へ束縛します。明示した科学参照は運転条件と区別して保持します。利用者が指定した量に加え、判定・計算・出力投影が使用した量も収録します。

| 欄 | 意味 |
|---|---|
| `request` | 正規化した完全要求。対象 `target` と `quantity` を必須とし、必要に応じて `related_state`、`definition`、`conditions`、`reference` を持つ |
| `status / value / unit / conditions` | 量の利用可否、採用値、単位、適用点・参照。状態や反応の科学判定は `assessments` にある |
| `selection_policy` | この完全要求へ実適用した採用方針 |
| `selected_record_refs / record_refs` | 採用した値・表現の原記録と、比較・代替・未審査を含む全引用記録。未確定時の採用参照は空 |
| `requirements / reason` | 未確定の理由と、必要な対象・量・担当作業。データの依存先は `data_request` に保持 |
| `operation / inputs / alternatives` | 使用した演算、原値・原記録・条件、比較できる別案。上流の完全要求は `inputs[].request_key` と `dependency_requests` から辿る |
| `alternative_state_ids` | 構造が競合した場合の候補状態ID |

上流入力は量名だけで引用せず、完全要求keyと、演算が使った `coefficient` 等で結びます。原記録の対象・量・値・単位と参照先を照合します。定義が異なる量、別の適用点、資料の不一致、必要条件の不足は別の結果として読んでください。[保存結果の整合](#保存結果の整合)

Pythonの `AnalysisResult.query(DataRequest, selection=None)` は解析時の条件と資料で量を照会します。`AnalysisResult.quantity_results` は読取り専用で、`document()` が返す通常の辞書は元の要求・結果から独立しています。別の採用方針で一時的に照会できます。その方針を正規結果へ保存する場合は、新しい `Case` に方針を指定して再解析します。[採用方針](input_reference.md#数値の採用要求)

同じ完全要求に熱化学の温度・標準圧を二通り記す場合は、それぞれの値を一致させます。NASA7の `thermochemical_model` は指定点を含む係数と温度域を返します。同じ点で値が一致しても、係数や温度域が異なる同順位のモデルがあれば、採用する資料の指定が必要です。[温度・標準圧の入力](input_reference.md#物理条件の記入先)

`delivery.reaction_ids` は納品する枝、`coverage` と `excluded` は対象範囲の納品・除外・保留・代替表現への置換と理由です。`required_keys` は納品に実際に必要な完全要求、`independent_keys` は個別対象・供給・構造入力に由来する要求です。全候補・計算依存・検討した代替は `quantity_results` で確認できます。`completion` は `requirements / selection / delivery` を区別します。探索、永続保存、強制providerの完了は [実行記録](#実行記録)で確認します。

`representation` は追跡する粒子人口の指定（`group`・`resolved`・未指定）、適合状態、`issues` の理由と次の作業、代替枝を保持します。群とその成分の混在、構成員を共有する群、要求した表現で供給・後続の経路が揃わない場合は `issues` を確認します。最終到達性は採用した枝の厳密な状態IDで再評価します。役割の同値を確定できない同一収支の記述は `metadata.event_overlap_unresolved` に残ります。数値付き納品で重ねて採用する場合の保留理由は `event_role_equivalence_unresolved` です。[集約状態と経路](#計算と経路)

候補のみ、または個別の `delivery.quantities.targets` の依頼は、反応の納品集合が空でも完了し得ます。全枝に必須量を要求して対象範囲が空の場合は `no_reactions_in_requested_scope` です。区分・過程を指定した必須量に該当する枝がなければ、`delivery.excluded` に `no_reactions_matching_quantity_scope` と量名・指定範囲を記録し、納品を未完了とします。該当する枝で資料が得られない場合は、その枝の `required_quantities_unavailable` から具体的な量要求を辿れます。他の採用枝はどちらの場合も引き渡せます。未生成の採用指定対象は `selection_pending` から辿ります。

例えば `standard_reaction_enthalpy_availability: pass` を納品条件に使うと、その命題の成立が反応採否に作用します。標準反応エンタルピーの値そのものを引き渡すときは、入力の `delivery.quantities` に `delta_h_standard_eV` を指定します。[必須量の範囲](input_reference.md#必須量を課す範囲)

## 判定と数値利用

`states[].assessments` と `reactions[].assessments` は、表示グループ名をキーに保存した科学判定です。各判定の `proposition` と `scope` が何を評価したかを示し、`verdict` は `pass / fail / unknown / not_applicable` のいずれかです。`basis` と `message` から根拠を、`requirements` と `dependencies` から必要作業と参照先を辿れます。`record_inputs` がある場合は、判定で使った原記録の対象・量・記録ID・`record_ref` を示します。

| 表示グループ | 枝や状態の `proposition` と評価範囲 |
|---|---|
| `conservation` と `consistency` | 反応の `element_charge_conservation`、`equation_consistency`、状態の `state_representation_consistency`。収支と対象・式形の整合 |
| `identity` と `state` | `state_identity_resolution`、`state_existence_support` と、反応側の `participant_state_identity`、`participant_state_support`。同定と存在支持は独立 |
| `electron_binding` | 気相基底アニオンの `ground_anion_electron_binding` と、反応側の `participant_ground_anion_electron_binding`。対象がなければ適用外 |
| `thermochemistry`、`standard_enthalpy`、`standard_gibbs` | 状態の熱化学資料の有無、反応の共通参照エンタルピー、指定点の標準ΔH°・ΔG°を個別に照合。 |
| `energy`、`energy_relation` | `intrinsic_energy_balance` と各過程の端点・しきい値等の関係。入射値を指定せずに評価可能。 |
| `collision`、`collision_comparison`、`penning_collision` | 指定入射での名目上の必要条件、根拠間・宣言幅を含む比較、該当するPenning電離の収支。 |
| `reaction_evidence`、`rate_coefficient`、`cross_section` | チャネル資料支持、速度係数の利用可否、断面積の利用可否を個別に評価。 |

![水素の2ケースの全5反応について、命題ごとの成立・未確定・適用外・未評価を並べた表](figures/09_assessment_results/09_assessment_results.svg)

保存した判定は、同じ枝について命題を横断して読めます。列は反応、行は表示グループの命題です。一つの段の結論が次の段の実行を止めることはありません。例えば電子によるHの電離では断面積を利用できますが、40 eVでのエネルギー必要条件は未確定です。H₂の総括解離式では500 K・1 barの標準反応量を得られますが、入射対を指定していないため固有エネルギー収支は未確定です。

採否の `delivery.verdicts` と `--require PROPOSITION=VERDICT` は `proposition` を指定し、`--judgment` は表示グループを指定します。採否で指定できる命題名は実行した判定から決まります。条件に該当する枝が空でも、命題指定と納品の結論を確認できます。表面の `equation_consistency` は壁指定と気相側の式形を照合するため、表面を含めた収支には表面種と量論の情報が必要です。[科学的な適用範囲](reaction_judgment_matrix.md)

`quantity_results` の `method_results` は資料側・計算側の状態、値、単位、採用原記録を示し、`selected_method` がその量の採用元を示します。両方法の値が使える `either` では資料値を採用します。値を得た方法、各方法で命題が成立したか、指定したジョブが成功したかは個別に保存します。例えばしきい値との整合が片方の方法でだけ成立する場合は、反応の `assessments.energy_relation.method_verdicts` を確認します。複数量を使う判定の方法の組合せは `method_comparisons` にあります。

`requirements[]` は `responsibility`・`target`・`quantity`・`reason` を持ちます。利用者が入力できる条件は `responsibility: user_inputs` で確認します。参加状態の集約は `dependencies` の `[state_id, assessment_key]` を参照します。状態の存在支持では、電子以外の参加状態に反証があれば `fail`、反証がなく未確定があれば `unknown` です。アニオンの電子束縛に使ったEAは `record_inputs` に残り、`records --quantity electron_affinity_eV` の `assessment_uses` から辿れます。

量の `inputs[].record_ref` は実際に使った科学記録を指します。同じ状態物性を別資料・計算と比較できる場合は `source_request` に対象・量・必要な相手状態・定義・参照を保存します。対象段に `when: always` を指定した操作は、その段で使った物性もこの要求で取得対象にできます。出典不足時の要求は `requirements[].data_request` にあります。

### 名目条件と根拠の比較

`energy.energy_constraint` は各端点の符号付き全内部エネルギー差 ΔE に対する条件 `E_COM operator ΔE` を表します。入射エネルギーは常に非負です。複数粒子出口の演算子は `>=`、明示した放射一生成物出口は `>`、孤立した固定一生成物出口は `=` です。`endpoint_lower_eV` と `endpoint_upper_eV` は比較対象となった ΔE の下端・上端です。個別の根拠や群の成分ごとに異なる値を含む場合、両端の間にある全値を測定したことは意味しません。CSVではこの三項目を `judgments/energy.csv` に保存します。読込み時には、保存済み資料と採用方針から得た全内部差、判定対象の出口、成立・不成立・未確定の結論と照合します。

`collision` は指定した衝突条件の必要条件です。量として一点を選べない場合も、同じ条件で比較可能な完結点値から、すべてで成立なら `pass`、すべてで不成立なら `fail`、判定が分かれれば `unknown` を保存します。比較だけが成立する場合、単一の余裕は空欄で、比較値は `alternatives` に残ります。一定の入射条件を束縛できた場合も、余裕を求めるには対応する全内部差が必要です。

`collision_comparison` は、採用条件に合う複数の完結点値、または適用できる単一記録の端点差の宣言幅を比較した場合に保存します。幅を使った余裕は `collision_energy_margin_declared_lower_eV / collision_energy_margin_declared_upper_eV` に原記録とともに残ります。複数寄与の計算系列が確定する場合は `calculation_report_sha256` と `calculation_stage` を辿れます。組合せが未確定の資料が残る場合、名目判定は `unknown` とし、比較できた値と出典選択の作業を示します。幅を含めると境界をまたぐ場合は `needs --detail` に根拠を再評価する作業が出ます。比較は保存した根拠内の判定感度を表し、統計分布や信頼水準は別途評価が必要です。[JCGM 100:2008 §5.2](https://doi.org/10.59161/JCGM100-2008E)

名目と根拠比較の両方の成立を抽出する場合は `--require collision_energy_necessary_condition=pass --require collision_energy_condition_across_compared_evidence=pass` を使います。比較を保存していない単一点の枝には、名目条件の指定だけを使います。[選択と表示](#補助表図)

### 元の数値量と利用目的

`quantity_results` では、元の記録の適格性と、指定した用途の結果を別々に読めます。例えば `rate_coefficient` の結果は `status`、選択した `dataset_id/kind`、`value/unit`、`estimated`、`requirements`、`reason` を持ちます。状態は `available / needs_input / needs_transform / unavailable / conflict / not_applicable` です。収支の反証で係数利用が `not_applicable` でも元記録を保持します。

`datasets[]` は元の量ごとの保存評価で、`kind` と `observable` が速度係数・断面積・確率・エネルギー移行係数等の量と意味を指定します。`valid / invalid / out_of_range / needs_input / reference_only / unreviewed / unavailable / conflict` から元記録の評価を、`disagreements` から競合する記録を確認できます。曲線として `valid` な断面積の点値欄は `null` です。点列・表・軸と適用域はevidence、携帯用の数表とハッシュは[引渡し](#反応セットと科学量の引渡し)で確認してください。明示のゼロは有効値です。正の値が数値表現の範囲を超える場合は `unavailable` となり、`external_models / numerical_evaluation_range` を残します。

`rate_coefficient` は同じ係数利用の結果を判定へ投影します。利用できる速度係数があれば `pass`、提供された元量の評価がすべて `invalid` または `out_of_range` なら `fail` です。適用外や未確定を含む詳細は各要求を見てください。分布積分や流束換算を必要とする場合は用途側に作業が残り、独立した直接係数が利用できる場合はその値を保持します。運動量移行断面積から反応係数を求めるには、対応する反応衝突の量も必要です。

数値原記録は `reaction_target` に正規の物理チャネル、`declared_target` に明示された原対象を保持します。同じ科学IDを別対象へ割り当てた場合は入力不整合です。同一対象の競合や拒否も原宣言を保持し、親記録が停止したofferと別の独立した適格offerを区別します。入力語彙と適格性の前提は[記録形式](registry_data_guide.md#反応とdataset)、選択結果の検査は[保存結果の整合](#保存結果の整合)を参照してください。

### エネルギー移行係数

`energy_transfer_coefficient` は `eV*m3/s` で、反応係数と独立した完全要求です。内部から全並進への正味流入は `internal_to_translational_energy_transfer`、第1人口から第2人口への並進移行は `projectile_to_target_translational_energy_transfer` で指定します。並進移行の直接資料では、ビーム・静止標的の役割と座標系、または二温度と `two_maxwellians_common_bulk_velocity` を照合します。足りない分布や二次条件はこの量に記録します。

内部から全並進への導出は、第三体・表面・安定化の宣言がなく、解像済みの中性二体で一方の内部状態変化と相手の保持を確認できる場合に適用します。内部エネルギーが増えない枝について、全内部差と直接の二体反応係数を使います。保存される `operation` は `isolated_binary_nonradiative_internal_transfer` です。`inputs` と `dependency_requests` は端点差・反応係数の完全要求を参照します。方向を指定しない等エネルギーの極限や係数0は0になり、方向宣言に反証がある場合はその理由を保持します。[現行モデルと式](reaction_judgment_matrix.md#エネルギー移行係数の物理モデル)

同一の定義・適用条件の直接資料と導出値は、実際に使った資料で採用方針を比較します。導出は `only` の全入力制約と `prefer` の最下位入力順位を使います。直接値の宣言幅または点と導出の点を照合し、同順位で異なる場合は選択を求めます。比較の相対許容差は `1e-9`、絶対許容差はゼロです。導出の入力を固定する場合は端点差と反応係数それぞれに採用方針を指定します。

## ラベルと不足率

`label` は `verdict`、`blocking_causes` と使用した量・状態の保存評価から導きます。例えば `satisfied / not_satisfied` は命題の成立・不成立、`available` は当該量の利用可能性です。

| ラベル | 対応する不足や結論 |
|---|---|
| `data_missing`・`input_missing` | 科学量・宣言・出典条件の不足、または利用者が供給できる物理条件の不足 |
| `review_required`・`identity_unresolved`・`selection_required` | 資料審査、対象の同定、記録選択 |
| `model_unsupported`・`interface_unsupported` | 必要な計算・変換モデル、または入力の入口が未対応 |
| `unresolved` | 原因が複合する、または一種類に特定できない |
| `excluded`・`out_of_range`・`conflicting_data`・`not_applicable` | 数値記録の除外、範囲外、宣言の競合、命題の対象外 |

`summary.coverage.judgments.<states/reactions>.<domain>` は `total`、対象外を除く `applicable`、ラベル・原因・命題の内訳を保持します。不足率は `data_missing / applicable`、分母0なら `null` です。`summary.coverage.quantities.<量>` は別の集計で、候補外・別条件・別参照・計算依存も完全要求ごとに数えます。`native_quantities` はその中の元記録評価です。全体で同じ記録を使う複数の評価があり得るため、評価件数と独立観測数は区別します。

`needs --data-missing` は `blocking_causes` に `data_missing` を含む保存済みの未確定を対象とします。 `work.target_tasks` は対象・量・作業で重複を除いた必要情報数、 `data_completion` は出典情報と調査の補完作業、 `coverage` は表示範囲の集計です。`Needs: 0 findings` は抽出した範囲の指摘件数です。探索の停止・納品の未完了はそれぞれ `generation`・`delivery`・実行manifestで確認します。

## 計算と経路

### 衝突条件と保存する量

衝突比較は、整数量論で入射二粒子を持つ各気相枝の条件に対して行います。入射対を指定した場合、対応しない枝の必要条件は適用外です。未知相では同定の作業を示し、元素・電荷・核種の収支は独立して保持します。[必要条件の根拠と限界](reaction_judgment_matrix.md#保存則状態対応端点差と衝突条件)

`input.conditions` は衝突対を束縛済みの完全状態IDで保存します。`collision_energy_eV` と座標系を直接指定する方法と、`collision_pairs` で対ごとに `projectile_state`・`target_state`・エネルギー・座標系・任意の `target_at_rest` を指定する方法があります。単一条件と対リストは排他的で、同じ二粒子の組は一件です。実験室系では入射側・静止標的と換算に必要な質量を確認します。単一衝突エネルギーを省いた電子・イオン衝突では、該当する入射エネルギー欄を実験室系として参照できます。`inputs[].input` は使用した入力欄を指します。対リストでは `conditions.collision_pairs[N].collision_energy_eV` です。

| 完全要求または保存量 | 読み方 |
|---|---|
| `state_energy_difference_eV` | 0 K参照端点の生成物−反応物差。CSVでは同名列、DNTでは `endpoint_difference` |
| `state_energy_difference_eV` に `definition: total_internal_state_difference` を指定 | 状態範囲と条件を揃えた全内部差。CSVの `total_internal_state_difference_eV` とDNTの `internal_endpoint_difference` はこの要求の表示 |
| `state_energy_difference_lower_eV / state_energy_difference_upper_eV` | 一方の反応側の一つの群で、全構成員の確認と該当量の比較が成立した場合の端点差の範囲 |
| `collision_energy_margin_eV` | 重心系の入射値から適用した全内部差を引いた余裕。使用した対・座標系は `inputs`、換算値が確定したときは `conditions.relative_collision_energy_eV` に保存 |
| `level_gap_1_eV`、`level_gap_2_eV` | 粒子別の終状態−初状態差。対応は `operation: level_state_pair` の `initial`・`final` で確認 |
| `proton_transfer_delta_h_eV / proton_transfer_delta_g_eV` | 対応する気相共役対のPA差／GB差。独立した熱化学量として保持。[熱化学値と出典](#熱化学値と出典) |

電子項原点などの参照差だけが有効なときも、参照差を保存します。全内部差と余裕は両端の該当自由度または証明された内部状態保持の対応が揃う範囲で評価します。式上の相殺で保持が決まらない場合は `external_models / internal_state_preservation` を残します。準位移行だけが確定した場合は粒子別準位差を使用できます。粒子別の差と残りの端点差を合わせた量は `operation: level_gaps_plus_remaining_endpoints` に演算入力を保持します。

0 Kの派生形成量を元の基底形成量と準位差に展開できた場合、`inputs` は係数付き原記録と係数なしの `derived_formation_record` を持ちます。同じ符号付き原記録に帰着する候補は一度比較します。共通の換算係数を持つ差は元の単位で合成してからeVへ換算します。重心系の値と端点差が浮動小数点上で同値か隣接する場合、丸めの範囲の残差を0として保存します。公称条件と数値の宣言幅を使った判定は [判定と数値利用](#判定と数値利用)を参照してください。

### 保存した枝からの到達性

供給は `pathways.seeds`、候補集合の到達性は `pathways.candidate` で確認します。各反応の全反応物が到達可能な場合に、正味の生成状態を次の段へ進めます。最小段数は `state_layers` と `reaction_layers`、到達した正味生成枝は `producer_ids` に保存します。終点の照会は、最小段数で並ぶ全生成枝と、それぞれの全反応物を支える枝をたどります。段数は供給からの依存関係を表します。

候補の `excluded` は保存則・過程の矛盾、固有収支の反証、参加状態への反証を示す参照を保存します。反証された供給には `excluded_seeds`、未確定の前提には `unresolved` を使います。未実行の衝突条件は不足に数えません。入射点で成立した枝だけの経路は `--require collision_energy_necessary_condition=pass`、納品した枝の経路は `--scope delivered` で確認します。候補の全体図・表には経路から外れた式も表示できます。

経路を指定する場合は `--target STATE`、必要に応じて `--start-state STATE`、`--via-state STATE`、`--terminal-reaction REACTION_ID` を使います。終点を単独指定した場合は、全反応物が揃う最小段数で同着する全経路を表示します。起点と共反応物は選択集合内で供給から支持される必要があります。`--seed` は明示供給の置換です。終端には対象状態を正味生成する枝を指定します。深さ0の点検枝は全候補・反応表に残ります。採否表の `inspection_only` は探索上限などにより展開されなかった枝を示し、後続の経路・納品集合には使いません。SVGメタデータには母集団 `scope`、表示条件、反応IDを記録します。[補助表と図](#補助表図)

`selection.csv` の `unmet_assessments` は採否を決めた命題と記録済みの結論を示します。参加状態の集約判定では、その結論を持つ状態を併記します。例えば `participant_state_support=unknown (He+@ground)` は He⁺ の存在支持が未確定な枝です。必要な量は `unavailable_quantities`、原判定と根拠は `candidates/judgments/` で確認できます。


供給済みの状態を終点だけに指定すると、段数0の `supplied` を返します。同じ始点を加えても結果は同じです。往復を調べるときは始点と終点の両方にその状態を指定し、経由状態または終端反応を加えます。たとえば `--start-state Ar@ground --via-state Ar@1s5 --target Ar@ground` は励起と基底への復帰を追います。始点を別の状態にした場合や終端反応だけを指定した場合は、終点を供給から除いて、その反応に必要な状態を独立に供給できるかを確かめます。

### 集約と成分を切り替える場合

`--level-resolution group` と `--level-resolution resolved` は、量論・過程・役割・安定化を揃え、同じ範囲に重なる枝を選びます。集約枝を個別枝へ置き換えるには、選択した個別枝で確認済みの全範囲を覆えることが必要です。部分的な構成員の確認や役割の不明な枝は、理由とともに出力へ残ります。群に反証があり有効な個別枝がある場合は、その個別枝を使います。`level_resolution_reason`、`level_resolution_coverage` と経路・DNTの対応情報から確認します。保存済み納品で指定した人口表現を更新する場合は設定を変えて実行します。[納品判断](#完全要求と納品の保存)

### 量の定義と独立した反応エネルギー

元資料の `Property.definition` から、IE・EAの `atomic / adiabatic / vertical`、励起の各成分、閾値の `channel_threshold / appearance_energy`、端点差の `products_minus_reactants` を確認します。出典、資格、原宣言、明示した不確かさ・条件はevidenceに保存します。適合する対象と定義を選んで使うため、元の量がeVであることだけでは相互に代用できません。入力フィールド・原IDの名前空間・再取得内容の比較・資格の意味は[科学記録の形式](registry_data_guide.md#科学量の定義と反応エネルギー)が正本です。

`records --quantity state_energy_difference_eV` の `energy_role` は、同じ端点の直接差 `direct`、D₀・IE・EA・準位差・形成量などの導出資料 `derived`、計算への使用が記録されていない `declaration` です。`energy_uses` から採用値・代替値と符号付きの使用係数を辿れます。直接量を固定する場合は `direct` の記録を選びます。同じ反応の有限温度量は、0 K差や断熱電離差とは異なる定義で保持します。

## 熱化学値と出典

`quantity_results` では、各熱化学量を完全要求別に読みます。反応の `assessments.thermochemistry` は共通参照での反応エンタルピー `delta_h_eV` の取得可否を示します。評価温度を指定すると、`standard_enthalpy` と `standard_gibbs` がその温度・標準圧での ΔH° と ΔG° の取得可否を個別に示します。温度を省略して熱力学段の `methods` で片方の量を明示した場合も、その量の判定を保存し、温度の不足を確認できます。いずれも量が得られたときに成立し、符号から反応の発生を判定することはできません。エネルギー単位は反応式1回あたりのeVです。

| 要求量 | 意味と保存条件 |
|---|---|
| `delta_h_eV` | 形成量の共通参照における生成物−反応物差。参照温度は `delta_h_reference_temperature_K`、宣言圧が共通の場合は `delta_h_standard_pressure_Pa` |
| `delta_h_standard_eV` | 指定温度の標準反応エンタルピー。使用条件は `delta_h_standard_temperature_K` と `delta_h_standard_reference_pressure_Pa` |
| `delta_g_eV` | 指定標準状態のGibbs反応エネルギー。使用条件は `temperature_K` と `standard_pressure_Pa` |
| `equilibrium_constant_number_density` | 標準Gibbs反応エネルギーから導く数密度形平衡比。使用条件は `temperature_K`、`standard_pressure_Pa`、密度次数 `equilibrium_constant_density_power` |
| `proton_transfer_delta_h_eV` と `proton_transfer_delta_g_eV` | 対応する気相共役対のPA差とGB差。参照温度は各 `proton_transfer_delta_h_reference_temperature_K`・`proton_transfer_delta_g_reference_temperature_K`、GBの標準圧は `proton_transfer_delta_g_standard_pressure_Pa` |

`available` は有限値と使用条件、`needs_input` は利用者の条件不足、`unavailable` は資格・対象・参照の不足や競合、未対応モデル、数値表現限界などを表します。保存モデルの温度範囲を外れた場合は `out_of_range` で値は `null` です。保存則で反証された式は `not_applicable`、核種収支が未確定の式は同定作業を伴う `unavailable` です。理由と必要作業は各量の結果から確認します。

形成量から求める差は、正味量論に寄与する全粒子の共通参照ごとに比較します。適格な参照が複数あり値を選べない場合は、`alternatives` に参照・値・原記録が入ります。個々の形成量は `rgen records RESULT --target STATE_ID --quantity enthalpy_formation_eV` で確認します。[形成エンタルピーの参照](registry_data_guide.md#形成エンタルピーの参照)

標準ΔH°・ΔG°には、指定温度で使える熱関数または同じ枝・向き・温度・標準圧の審査済み反応量を使います。NASA7の点評価では、式の両辺で状態ごとに相殺した後、正味の量論係数がゼロでないすべての種に共通する標準圧で係数を比較します。自由電子や表面を含まず、同定済みの気相基底状態だけで全項が厳密に相殺される場合は、熱関数を補わずに反応の標準ΔH°とΔG°がゼロと決まります。明示した標準反応量の `record` は、標準圧未指定ならその記録の宣言圧を使います。熱化学の標準圧は参照圧で、装置の運転圧に対応する共通入力欄は現行版にありません。[評価温度と標準圧の指定](input_reference.md#物理条件の記入先)

理想気体の数密度形平衡比は、標準平衡定数 $K^\circ=\exp[-\Delta_\mathrm{r}G^\circ/(k_\mathrm{B}T)]$ に標準数密度 $n^\circ=p^\circ/(k_\mathrm{B}T)$ の $\Delta\nu$ 乗を掛けて求めます。$\Delta_\mathrm{r}G^\circ$ は反応式1回あたりの値、$\Delta\nu$ は生成物側を正とした気相粒子の正味量論数です。指数はeVどうしで無次元化し、数密度は標準圧をPa、熱エネルギーをJで扱ってm⁻³とします。例えば $\Delta\nu=1,-1,0$ のとき、保存する単位は順に `m-3`、`m3`、`dimensionless` です。[IUPACの標準平衡定数](https://goldbook.iupac.org/terms/view/S05915)・[数密度への換算](../src/reactgen/thermo.py)

前述の全項相殺では ΔG°＝0、Δν＝0 なので数密度形平衡比は1（無次元）です。電子衝突の標準ΔG°・平衡比は現在の熱平衡モデルの適用範囲外です。表面を含む熱化学には表面側のモデルが必要です。逆反応係数を得るには別途速度論の情報が必要です。

状態の `proton_affinity_eV`・`gas_basicity_eV` は `DataRequest.related_state` で共役酸を指定できます。PAは温度、GBは温度と標準圧で照合します。適格な対と物性記録があれば、入射エネルギーの有無にかかわらず差を保存します。候補外の共役酸の同定根拠も `record_refs` に残り、採用数値の参照と区別できます。[NISTの定義](https://webbook.nist.gov/chemistry/ion/)・[IUPACのPA定義](https://goldbook.iupac.org/terms/view/P04907)

`rrho_e0_eV` は電子エネルギーと零点振動エネルギーの和 E₀、`rrho_enthalpy_increment_eV` は H°(T)−E₀、`rrho_entropy_eV_per_K` は S°(T,p°)、`rrho_gibbs_increment_eV` は G°(T,p°)−E₀ です。全て一粒子あたりの値で、同じ端点・温度・標準圧の状態点を指定します。`delivery.quantities.targets` の `target` に状態を指定すれば、反応の列挙が空でも照会・納品できます。NASA7の `thermochemical_model` は採用した各種の係数と温度域を返します。反応セット全体を特定の温度区間で使うには、利用側で全種の適用域を照合します。[RRHO状態点の計算と利用](computation_design.md#rrho状態点の納品)

### 標準反応エンタルピーとギブズエネルギーの組

同じ反応に使う一組を要求する量名は `standard_thermochemistry_pair` です。`delivery.quantities.per_reaction` で採用候補の各反応に、`delivery.quantities.targets` で特定の反応と評価点に指定できます。ΔH°とΔG°を別々に要求する設定では、それぞれの方法で使える値を納品します。一組を要求した場合は、その二つの採用結果を結合できることが納品条件に加わります。例えば同じ気相基底原子同士の弾性散乱では、個々の標準ΔH°とΔG°は相殺で0と決まりますが、採用した熱化学モデルがないため組は `not_applicable` です。

| 確認対象 | 組としての成立条件 |
|---|---|
| 反応と評価点 | 同一の反応、方向、状態、正味量論に対する標準反応量で、温度と標準圧が一致する。 |
| NASA7 | 寄与状態ごとに、温度域・係数・標準圧・積分定数が対応し、全種の元素参照基準と生成量の参照温度が一致する。 |
| 気相RRHO | 各成分の熱補正原本が同じ親端点に結び付き、反応式、過程、電子計算の段階・モデル、状態ごとの熱寄与・回転対称数・電子縮退度が対応する。 |

正規結果の `dependency_requests` はΔH°とΔG°の完全要求、`inputs` は成分の役割と要求キー、`conditions` は評価点を示します。利用可能な組の `thermal_basis` にモデルと参照の根拠が入ります。ΔH°とΔG°を別の資料系から採った場合、または同じ資料名でもモデルの一致を確かめられない場合は理由を記録し、個別量の採用結果を保持します。

`delivery.yaml` では組の `components.enthalpy` と `components.gibbs` が同梱した成分の要求キーを指します。それぞれの `quantities` エントリから採用値（反応式1回あたりのeV）と出典を読めます。RRHOでは `thermal_basis.report_sha256_by_role` から各成分の熱計算原本を参照できます。別々に保管された熱計算報告でも、同じ親端点と熱力学的内容を照合できれば組として使えます。

個々の反応・状態点での整合を示す出力です。別の温度では、NASA7を使う場合は各寄与種の係数がその温度を覆うことを確かめて再評価します。RRHOの点値を使う場合は新しい温度・標準圧で熱補正を求めます。複数の異なる反応を組み合わせた熱化学サイクル全体の整合は、個々の組からは確定しません。開発ツリーの `cases/h2_n2_thermochemistry/config.yaml` では、H₂とN₂に共通の計算設定を与え、H₂解離だけに例外を指定して組を要求しています。

受領側は、納品ディレクトリだけで対象反応、評価点、二つの値を読み出せます。

```python
from pathlib import Path
from reactgen.delivery import read_delivery

package = read_delivery(Path("thermal_model"))
quantities = package["quantities"]
for pair in quantities.values():
    if pair["request"]["quantity"] == "standard_thermochemistry_pair":
        h = quantities[pair["components"]["enthalpy"]]
        g = quantities[pair["components"]["gibbs"]]
        print(pair["request"]["target"], pair["conditions"], pair["thermal_basis"]["model"],
              h["value"], g["value"], h["unit"])
```

## 補助表・図

### 対象範囲と選択

表や図を見る前に母集団を確認します。`candidates` は生成・点検した全候補、`delivered` は保存済みの納品集合、`requested` は納品判断の対象範囲です。納品0件なら `delivered` は空です。

| 照会 | 納品判断を持つ結果の既定 | 直接解析の既定 |
|---|---|---|
| `view --kind csv / dnt`、経路図・端点図・準位図、HTMLの初期表示 | `delivered` | `candidates` |
| `view --kind screening-outcomes` | `candidates`。納品枝だけを数えるには `--scope delivered`。 | `candidates` |
| `view --kind families` | 全候補を区分別に集計し、納品判断を列に含める。 | 全候補を区分別に集計する。 |
| `needs` | `requested` | `candidates` |

| オプション | 選ぶもの |
|---|---|
| `--family`・`--process` | 衝突区分、宣言過程または保存した重粒子準位移行の分類 |
| `--require PROPOSITION=VERDICT` | 指定した命題と結論を持つ枝 |
| `--require-available QUANTITY` | 定義・関連状態・明示参照を指定しないCase基準点の完全要求で、量が `available` の枝 |
| `--level-resolution group/resolved` | 候補などの群と成分の重複に対する表示上の選択。納品集合の粒子表現は実行時に確定し、`--scope delivered` と併用できません。[集約と成分](#計算と経路) |
| `--judgment KEY` と `--verdict` | 判定表の表示グループとその結論。`--verdict` は `--kind csv --judgment KEY` と併用 |

反応条件を複数指定した場合はすべてを満たす枝を選びます。反応選択のオプションは `csv / dnt`・単体図・`report` と `needs` で使えます。到達性は選択済みの反応集合内で求めます。[計算と経路](#計算と経路)

### 表と図の出力

#### 衝突区分ごとの出力

`analyze` と `run` は出力先直下の `families/` に次の表を作ります。表の分母は保存された候補枝で、同じ式でも過程や粒子の役割が異なる枝、個別準位と集約群の候補を含みます。各反応IDは一つの区分に一度だけ現れます。

| ファイル | 対象と読み方 |
|---|---|
| `summary.csv` | 区分ごとに1行。`candidates` は候補数、`conservation_pass`・`consistency_pass` は個々の命題の成立数です。`energy_*` は出口モデルに許容される非負の重心系入射エネルギーが存在するか、`collision_*` は指定した入射点が必要条件を満たすかを数えます。各列群は対応層を実行した場合にだけ現れます。`run` の採否列の和は候補数と一致します。 |
| `electron.csv` | 入射側に自由電子がある気相過程。電子衝突電離で生じたイオンは生成物です。 |
| `ion.csv` | 入射側に荷電重粒子がある電子入射以外の気相過程。イオン–中性とイオン–イオンを含みます。 |
| `neutral.csv` | 入射側が中性重粒子の気相過程。生成物に電子やイオンを含む中性粒子衝突電離もここに入ります。 |
| `surface.csv` | 表面過程として宣言された枝。表面の指定と整合性は反応別判定で確認します。 |

区分は正規反応の `family` を使います。原資料が入射側と矛盾する区分を宣言した場合も、宣言された区分の行に式の整合判定を残します。区分別の明細は初到達に基づく探索深さ `depth` の順です。点検専用の枝は深さ0です。各判定の列は保存済みの独立した結論で、先行する判定を通過した累計ではありません。任意判定を省いた場合は対応列を省きます。直接解析には納品判断がないため採否列を省きます。

`in_search_scope` は設定の区分・過程フィルターがその区分を許すかを表します。`overall_search_complete` は保存された探索全体の完了状態で、全区分に共通です。候補数が0の区分にも集計行と見出しだけの明細があります。探索が未完了なら、打切り理由を `metadata.generation` で確認できます。`outside_requested_scope` は生成後の納品要求の範囲外です。個々の枝の保留理由や必要量は明細の `reason` と `unavailable_quantities`、判定の根拠は反応IDに対応する判定別表にあります。

既存の保存結果からは `rgen view RESULT --kind families` で再生成できます。`--out DIR` を指定すると5表をその直下に保存します。Pythonでは `reactgen.reaction_selection.reaction_families(export.read(path))` が各区分の `reaction_ids`、入力範囲、記録された判定別の件数、および納品判断がある場合の採否別件数を返します。

モデルへの引渡しでは `delivery.yaml` の `reactions[].family` に採用枝の同じ区分が入ります。`read_delivery` は電子・イオン・中性・表面の4値を受け付けます。個別の量要求だけで同梱された反応は `independent_reaction_targets` に分かれます。

#### 全候補表と条件抽出

`rgen view RESULT --kind csv --scope candidates` は `states.csv`・`reactions.csv` と `judgments/` 内の反応・状態の判定表を正規結果の隣に再生成します。`states.csv` の `electronic_state / multiplicity / j` は採用した電子状態帰属に基づき、未確定なら空欄です。`j` は個別原子準位の全角運動量量子数です。状態の存在支持は `judgments/state-support.csv` にあります。別結果の表があるディレクトリへの書込みは事前に検査します。

`run` の `selection.csv` は各候補の採否 `disposition`（`delivered / pending / excluded / alternative / superseded`、または要求範囲外 `outside_requested_scope`）、理由、未充足量を記録します。`delivered/reactions.csv` は納品枝だけの一覧です。絞り込みも出力先の上書きもない `rgen view RUN --kind csv` はこの2表を再生成します。

判定で絞った納品表は `delivered/judgments/`、さらに条件で絞ると `delivered/filtered/` に入ります。候補側の条件抽出は正規結果の隣の `selection/` にあります。例えば `--kind csv --scope candidates --family ion --judgment energy` なら `selection/energy.filtered.ion.csv` です。正規結果のファイルを直接渡した場合は、その親が `delivered/` の配置元です。条件の異なる抽出を並べて残すには `--out DIR` で出力先を分けます。指定先の納品CSVには `.delivered` が付きます。

| 出力 | 読み取る内容 |
|---|---|
| `judgments/energy.csv` | 状態の参照端点差、全内部差、出口モデルの制約と根拠。 |
| `judgments/collision.csv` | 入射対、入射値と座標系、重心系値、端点差、余裕と根拠。役割未確定の場合は `collision_entrance` に入射側の状態、入力欄は `collision_input` |
| `judgments/reaction_evidence.csv` | 当該チャネルを支持する保存判定・理由・資料根拠。閾値の原値・定義は出典側を参照 |
| `judgments/thermochemistry.csv` | 共通の生成参照における反応エンタルピーの取得可否、値、参照温度・標準圧 |
| `judgments/standard_enthalpy.csv` と `judgments/standard_gibbs.csv` | 指定した熱化学温度での標準反応エンタルピー・標準反応ギブズエネルギーそれぞれの取得可否、値、条件 |
| `judgments/rate_coefficient.csv` と `judgments/cross_section.csv` | 各量の数値利用判定、値・単位、出典データセット、不足 |
| `reaction_quantities.csv` | `evidence.observable_records` のうち、過程・安定化も一致する標準反応量と経路障壁の原記録。温度・標準圧または経路・向き、定義、審査、出典ごとに一行 |

### 単体図とオフラインHTML

ネットワーク図は状態と反応を探索深さ、または指定経路の段で左から右に並べます。探索深さは供給から必要な段数です。反応次数や反応時間を表す軸としては使えません。点線は以前の段から利用できる状態、破線の支持枝は共反応物の供給経路を表します。化学量論を含めて各枝を確認する場合は二部図を使います。

| 図の指定 | 何を読み取れるか |
|---|---|
| `state-network` | 参加する状態どうしを枠付きノードと有向辺で結ぶ。辺の色と凡例が衝突区分または反応過程を示す。多体枝の対応が一意に投影できない場合は、図の描画対象数を確認し、反応二部図でその枝を調べる。 |
| `reaction-network` | 状態と反応を別のノードにし、各反応の共反応物・生成物・量論係数を結ぶ。図葉が複数ある場合も、選択集合の反応を反応IDで追跡できる。 |
| `energy-profile` | 横軸は反応段、縦軸は始終状態の端点エネルギー（eV）。同じ基準で正味の物質収支をつなげられる経路を接続し、分岐・異なる基準は分けて表示する。端点を結ぶ線から遷移状態や活性化障壁の高さは読めない。 |
| `level-diagram` | 原子のイオン段階・Jごとの束縛準位と電子衝突の接続。存在が支持され、採用済みの電子状態帰属に J があり、同段階の基底と電離限界を照合できた準位を表示。図には描けた枝数と対象枝数、HTMLとSVGメタデータには省略理由別の件数を収録 |
| `screening-outcomes` | 判定別の件数比と分母。`Allowed COM energies` は重心系入射エネルギーの許容域の有無。`collision` を実行した場合は指定点での判定を入射対別にも表示。未実行の層を省略し、記録なし・適用外を区別 |

`output.views: [{kind: report}]` で既定のレポートを指定すると入口は `RUN/figures/index.html` です。単体SVGとオフライン資産 `assets/` が同じディレクトリに入ります。閲覧用に移す場合はディレクトリごとコピーしてください。条件付きレポートのパス、ハッシュ、省略した図の理由は `run.yaml.figures` で確認します。

HTMLでは全候補・納品枝・各判定の結論を切り替え、反応式・ID・過程・参加状態を検索できます。採用条件の累積表示は `delivery.selection.verdicts` の命題を順に適用した集合です。最終採否は必須量・準位表現・到達性も含むため、納品集合は `delivery.reaction_ids`、枝ごとの理由は `selection.csv` に照合します。判定内訳の標準SVGの母集団は全候補です。

`rgen view RESULT --kind KIND --out DIR` は単体SVGを出力します。PNGはオプション依存を導入して `--format png` で指定します。既定の単体図の出力先は `figures/queries/` です。ネットワーク2種・端点図・レポートでは `--target`、`--start-state`、`--via-state`、`--terminal-reaction` で経路を選べます。指定がなければ選択集合全体が対象です。設定の `output.views` ではキーをスネークケースで指定し、供給は `seeds` のリスト、判定条件は `require: {命題: 結論}` で指定します。[供給・共反応物と経路指定](#保存した枝からの到達性)

大きな反応二部図は深さ・衝突区分ごとに分冊します。HTMLで図葉を選ぶと枝数と全体件数が読め、図葉単独で保存できます。描けるデータが0件の場合は空の科学図を生成せず、CLIまたはHTMLに理由を返します。CLIで大きな二部図を単体指定した場合は、全図葉を番号付きSVGまたはPNGに保存し、図葉索引のパスを返します。元の値・条件と出典は `rgen records RESULT --target ID --detail` で確認できます。レポート一式の再発行では結果・条件・描画版と各ファイルのハッシュを確認します。既存一式が異なる場合は新しい `--out` を指定してください。

Pythonでは、保存結果の読込みで得たSHA-256を同じ結果とともに渡します。次の例は `workflow_result/figures/queries/` に全候補の判定内訳を保存します。

```python
from pathlib import Path
from reactgen import export
from reactgen.views import view

run = Path("workflow_result")
saved = export.read_artifact(run)
figure = view(saved.payload, run, "screening-outcomes", source_hash=saved.sha256)
print(figure.path or figure.omissions)
```

### 記録と必要作業の照会

`rgen records RESULT --target ID` は、保存した原宣言 `records` と、対象・定義・条件・参照ごとの `quantity_results` を返します。各記録の `target_match` は `exact / compatible / related` の照合範囲です。量の結果に含まれる `datasets[]` は元量の評価、`dataset_id` は採用した記録です。`--quantity` は原記録と量結果の両方を絞り、`--detail` は保存した適用条件、選択、不一致、不足と原宣言の詳細を表示します。候補外の計算参照状態の `target_scope` は `calculation_reference` です。`calculation_assets` は確認した原本とハッシュ、`calculation_asset_error` は確認不能の理由です。

`rgen needs RESULT` は科学判定の指摘 `needs` と、対象・量・責務ごとの必要作業 `work` を返します。`--detail` の `details` は対象と理由、`work_details` は必要情報とその影響先です。科学参照を含む `data_request` を保持し、同じ依存先に由来する所見を作業として重複計数しません。量と依存先の作業は選択した枝・参加状態に揃えます。絞り込みのない設定実行の照会では候補外の独立要求も確認できます。

`needs --target STATE_ID` は、まず指定範囲と反応フィルターを適用し、その集合内で指定状態までの最小AND深さを満たすすべての条件付き支持枝を照会します。`selection_scope.target_pathway` に対象、到達性、支持枝数を示します。絞り込みで前段を外すと後段の支持も失われます。[到達性の規則](#計算と経路)

`needs` の `delivery.completion`、`selection_pending`、人口表現は、照会範囲を変えても保存済みの全体判断です。`--detail` の `delivery.pending` は表示範囲内の保留枝です。`needs` と `records` は既定でYAML、`--format text` で同じ保存内容の要約を返します。

### DNT向けの出力

`rgen view RESULT --kind dnt` は、量論係数1の気相イオン・中性粒子各一者を入口に持ち、保存則と過程の判定が `pass` の二体枝から前処理を行います。第三体・表面・外部安定化を宣言した枝と、入口・出口状態の存在や基底アニオン束縛に反証がある枝を除外します。衝突エネルギー・文献支持の反証や未確定は理由付きで保持します。件数は到達性や断面積を確定した数と区別してください。[DNTの科学的範囲](reaction_judgment_matrix.md#dnt向け出力の役割)

| 出力 | 内容 |
|---|---|
| `dnt_pairs.csv` | `projectile_state / target_state` の粒子対、候補数、換算質量、物性値と出典区分、双極子から見たモデル候補 |
| `dnt_channels.csv` | `reaction_id` ごとの式・過程・保存判定、端点差・閾値・重心系値・余裕、代替余裕と重複枝 |
| `dnt_inputs.yaml` | `format: reactgen_dnt_preprocessing`、`schema_version: 3`。元の結果形式・資料指紋・探索と条件の `analysis`、状態、粒子対とチャネル、`energy_records` にある計算根拠 |

物性の点値は正規量結果の基準点を使います。評価がない場合は `not_evaluated`、競合や不足があれば保存した理由を保持します。両質量が使える場合の換算質量は `m_ion × m_neutral / (m_ion + m_neutral)` です。双極子の点値が0なら `dnt_plus`、正なら `dnt_plus_dm`、未確定なら `null` がモデル候補です。`overlapping_reaction_ids` と `unverified_overlap_reaction_ids` は、役割まで確認した重複と未確認候補を分けます。受領側で状態範囲、チャネル、相互作用、格子、ソルバー形式を決めます。

CSVはBOM付きUTF-8で、ゼロ値と空欄を区別します。対象対がなければ見出しのみ、YAMLは `pairs: []` です。既定の出力先は全候補で正規結果の隣の `dnt/`、納品で `delivered/dnt/` です。フィルター付きは候補で `selection/dnt-<条件のハッシュ>/`、納品で `delivered/filtered/dnt-<条件のハッシュ>/` です。例えば `output.views: [{kind: dnt, scope: candidates, family: ion}]` は保存後の `view --kind dnt --scope candidates --family ion` と同じ選択になります。実行時に発行したファイルは `run.yaml` の `dnt`、選択条件はDNT入力の `analysis.reaction_selection` から確認できます。照会時に `--out DIR` で出力先を指定できます。

## 反応セットと科学量の引渡し

`rgen export RUN --out DIR` は、実行状態が `complete` または `incomplete` の設定実行ディレクトリか、その `run.yaml` を受け付けます。出力先は新規または空のディレクトリです。保存済みの納品反応を `reactions` に、利用可能な必要量を完全要求key別の `quantities` に出力します。対象量は納品反応とその参加状態への必須要求、および `delivery.independent_keys` の独立要求です。独立要求の対象反応が納品集合外にある場合、その枝は `independent_reaction_targets` から辿れます。

受領者用の `delivery.yaml` では、対象の反応と完全要求を先に選び、採用した値または数表とその条件を読みます。

| 読みたいこと | 欄 |
|---|---|
| どの反応・量を受領したか | `reactions` と `quantities`。独立量だけを指定した納品集合外の反応は `independent_reaction_targets` に入る。 |
| 何が未完了だったか | `source_run` に元結果のSHA-256、探索・採否・納品・補助公開の状態、`unavailable_requests` 等を保存。 |
| 数表をどの条件で使えるか | `curve.asset` が同梱表の相対パスとSHA-256を示す。`unit / independent_variable / axis_unit / validity` で単位・軸・適用域を確認する。 |
| 採用元と再読込み | `sources` に原表現・パラメータ単位・原表の実測 `table_sha256` を保持。`reactgen.delivery.read_delivery(Path(DIR))` が公開schema、量・採用出典・同梱表の対応と完全性を確認する。 |

曲線では宣言された適用域と表がともに覆う範囲を使用します。軸単位は原資料の `parameter_units.x`、省略時は `validity.unit` と照合します。条件点のスカラーは値・単位・条件を、NASA7の熱関数は `model` を読みます。[引渡し形式のschema](../src/reactgen/delivery.schema.yaml)

NASA7の納品には低温・高温係数、温度域と境界温度、気相、標準圧が入ります。`read_delivery` はこれらを採用資料・審査範囲・出典の限定指定と照合し、要求で温度・標準圧を指定した場合はその点をモデルが扱えることも検査します。NASA7または電子状態帰属の原資料と要求で分子構造の表記が異なる場合は、その資料が宣言した構造と解析時の照合結果を引き渡します。受領側に構造エンジンがある場合はグラフを再照合します。構造エンジンがない環境で別表記を使うには、同じ原構造と対象の照合記録が必要です。

`export` は保存済みの採用結果を引き渡します。原資料の値や単位を訂正して係数を再評価する場合は、元の設定で `rgen run --config CONFIG --out NEW_RUN` を実行してから、その結果を `export` してください。

粒子群については、既知の構成状態を同梱します。構成が完全と確認された群は `complete_membership_record` と `membership_source` から根拠を確認できます。構成状態の同梱は供給粒子や納品反応を増やしません。

引渡しが成立すると、`export` は `source_run.status` が `complete` なら終了コード0、`incomplete` なら1を返します。要求した反応と量をすべて渡せても、元の実行で図の発行に失敗していれば1です。`source_run.completion` と `source_run.output_publication` で未完了の箇所を確認してください。必要な数表が読めない、またはハッシュが異なる場合は終了コード2で、受領用の出力を確定できません。資料を引き渡す場合の利用条件は原典ごとに確認します。[出典・配布条件](source_license_policy.md)

## 保存結果の整合

`analyze`・`run`・Pythonの `export.write` は新規または空のディレクトリに保存します。`result.yaml` は検証した内容を一度の置換で公開し、補助表と図は個別に発行します。補助出力が失敗しても保存済みの正規結果は照会できます。設定した図を一部発行できなかった `run` では `needs` で図と理由を確認でき、`export` は使える反応と量を引き渡します。[実行と終了状態](#計算報告と完了)

読込みはschemaに加え、有限値、正規IDと参照、対象・条件・原記録・採用方針、量の依存関係、集計と完了の整合を確認します。導出量は、保存済み原記録で量・単位・演算入力・代替値を再照合します。保存時の構造対応と確認状況を保持し、科学計算エンジンや外部取得を起動しません。元の数表からの科学的な再評価は再解析で行い、引渡しに必要な表は[引渡しの境界](#反応セットと科学量の引渡し)で照合します。

CSVは正規結果から生成する補助表です。`export.read(..., verify_views=True)` はその場で導いた各表と実ファイルの内容を比較し、欠損や変化を報告します。通常の照会は正規結果だけを検証して読めます。候補表の再出力は `rgen view RESULT --kind csv --scope candidates` です。実行記録経由の照会は引き続き正規結果そのもののSHA-256も照合します。YAMLは同一mappingの明示重複キーを拒否し、`<<` の継承は明示値を優先、複数元では先に書いたmappingを優先します。[YAMLのmerge規則](https://yaml.org/type/merge.html)
