# 公開出力仕様

解析の結論を読み取る正本は `result.yaml` です。表・図・不足一覧・引渡しは、この結果の同じ対象・判定・量を参照します。初めて実行する場合は[通常利用](../README.md)、物理的な判断の根拠は[気相反応の対応範囲](reaction_judgment_matrix.md)、記録を入力する場合は[科学記録の形式](registry_data_guide.md)を参照してください。

| ファイル | 役割と現行形式 |
|---|---|
| `result.yaml` | 全候補の科学判定・完全要求ごとの量評価・設定実行時の納品判断。schema 15。[正規結果](#正規結果)・[公開schema](../src/reactgen/result.schema.yaml) |
| `run.yaml` | `run` の実行記録。形式6。操作、成果物参照、全体の完了状況を保持。[設定実行と必要量の照会](#設定実行と必要量の照会) |
| `delivery.yaml` | `export` で作る受領者用の反応・量・出典・数表参照。形式 `reactgen-delivery/1`。[引渡し](#反応セットと科学量の引渡し) |
| `snapshot.yaml` | 科学記録の共通入力、または取得・計算の成果。version 3。[入力形式](registry_data_guide.md#snapshotの入力例) |

`view`・`records`・`needs` は、`result.yaml`、解析結果ディレクトリ、`run.yaml`、設定実行ディレクトリを受け付けます。ディレクトリには直下に `result.yaml` と `run.yaml` の片方が必要です。manifest経由では `artifacts.result` の実行ディレクトリ内の相対パスとSHA-256を検証します。正規結果を直接指定した場合の照会範囲はその結果に限られます。旧版の結果が必要な場合は、現行の入力で実行し直してください。[保存結果の整合](#保存結果の整合)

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
| `summary` と `helper_views` | 候補・判定・量評価の集計と、正規CSVの相対パス・期待SHA-256 |

### 探索範囲と判定の選択

`input.limits` が探索上限、`input.screening.families` と `processes` が探索する衝突区分と過程です。過程名は全衝突区分に対する名前か `family:process` で指定します。`neutral:energy_relaxation` は中性の `elastic`・`v_t_relaxation`・`r_t_relaxation` の選択名です。イオン・中性の重粒子衝突における `ion_pair_formation` の枝は、対応する衝突区分の `collision_induced_dissociation` でも選べます。複数名で選べる枝の正規IDは一つです。[入力例](../README.md#探索する反応と判定を選ぶ)・[過程の適用範囲](reaction_judgment_matrix.md)

`metadata.generation` の `complete` と `completion` は選択した有限範囲の探索結果です。`stop_reason`、`trials`、`unexpanded`、`gaps` は停止理由、試行数、上限で未展開の対象、依存情報や表現の不足を示します。深さ上限は機械生成・資料由来・明示式に共通し、実際に未登録となる新規枝がある場合に打切りを記録します。選択した過程を機械生成も入力チャネルも供給できない場合は `gaps` の `operation: selected_process` に残ります。`input_scope` の `atom / diatomic / central_ligand / formula_only` は式の表現範囲です。[探索と物理同定の設計](core_design.md#物理状態と反応モデルの設計原則)

`limits.expand_unresolved_states: false` は、機械生成の気相重粒子の入口を明示供給と `identity_scope: state` かつ `state.scope: level/term` の状態に限ります。集約を含む生成物や、登録済み粒子を使う明示式・資料由来チャネルは保持します。範囲選択は `input.limits`、上限到達は `metadata.generation` で確認します。

`input.screening.layers` は任意判定の順です。省略時は `state`、`thermochemistry`、`energy` を実行し、`kinetics` と `reaction_evidence` は明示した場合に実行します。保存則と式の整合は基本判定です。任意判定を省いた場合は対応する `assessments` と判定別CSVが省かれます。明示した量要求の評価は独立しており、省略した判定や未要求の量は資料の不足に数えません。[判定と数値利用](#判定と数値利用)

明示式を指定した場合、`input.reactions[]` に `equation`、`process`、任意の `stabilization` を保存します。式だけで宣言した粒子は供給に加わりません。反応物が探索で揃い、収支と宣言過程に反証がない枝は、上限内で生成物を展開します。個別点検だけの枝も保持するため、結果の全件数は探索上限を超える場合があります。探索した枝の `depth` は、全反応物の初到達深さの最大値に1を加えた値です。点検だけの枝と、そこで初めて現れた状態の `depth` は0なので、実供給は `metadata.supply_state_ids` から判断します。[経路の照会](#計算と経路)

### 状態・反応・証拠の参照

状態の `id`、`composition`、`charge`、`phase`、`structure`、`identity_scope` と `state` が物理対象を表します。`state` は内部状態の `kind`、`scope`、`label` と該当する寿命制約を保持します。`classes`、`origin`、`depth`、`introduced_by` は生成の情報で、`state_axes` は表示用です。集約の `members` は確認できた構成準位、`complete_membership_record` は全構成の根拠です。式には反応物・生成物の状態IDと正の化学量論数を持ちます。反応の `family`、`process`、`third_body`、`surface`、`stabilization` と `transformation` から対象枝を辿ります。[状態と反応の設計](core_design.md#物理状態と反応モデルの設計原則)

| キー | 追跡できる対応 |
|---|---|
| `metadata.reaction_aliases` と `metadata.reaction_declarations` | 同じ物理チャネルと確定した元反応IDから正規IDへの対応、原反応と参加状態の `state_aliases`。役割が確定した変換を `transformation`、同じ式の別解釈を `alternatives` に保持 |
| `metadata.input_structure_bindings` | `structures` の入力と、確認した `state`・`smiles`・必要な `record_refs` の対応 |
| `metadata.molecular_source_bindings` | 資料ごとの `record-ref` と物理対象の対応。決定は `bound`（対応先 `target`）、`unbound`、または `unresolved`（`graph_unavailable`） |
| `metadata.charge_pair_correspondences` | IE・EAで実際に考慮した気相基底の電荷段対応。完全要求別の `request` と `correspondence`。区分は `ordinary / named / unresolved` |
| `metadata.model_state_definitions` と `metadata.verified_state_aliases` | 独立した候補状態の定義、確認済みの状態名から正規構造付きIDへの対応 |
| `metadata.backends` | 解析時に実際に使った任意backendの版。現行のキーは `rdkit` |

状態IDの例は `Ar@ground`、`Ar+@ground`、`Ar^2+@ground` です。照会や再解析時の指定には正規結果の完全IDを使います。検証済みの別状態名を `view --target`・`--seed` および `records --target` に使えます。再解析で端点が統合された反応の指定は新しい `reactions.csv` のIDに従います。

科学記録の参照は `record_id` と原宣言を区別する `record_ref` を持ちます。`states[].evidence.records` は評価に渡した照合記録、`related_records` は同組成・電荷等の関連資料です。候補外の記録は `scientific_records`、計算参照状態は `metadata.calculation_reference_state_ids` から辿れます。証拠の照合結果は資料の審査資格と独立です。構造対応の未確定は再読込みで保持し、結論を更新する場合は再解析します。[照合・原宣言の形式](registry_data_guide.md)・[保存結果の整合](#保存結果の整合)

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

Pythonの `AnalysisResult.query(DataRequest, selection=None)` は解析時の条件と資料で量を照会します。`AnalysisResult.quantity_results` は読取り専用で、`document()` が返す通常の辞書は元の要求・結果から独立しています。別の採用方針で一時的に照会できます。その方針を正規結果へ保存する場合は、新しい `Case` に方針を指定して再解析します。[採用方針](#数値の採用要求)

`delivery.reaction_ids` は納品する枝、`coverage` と `excluded` は対象範囲の納品・除外・保留・代替表現への置換と理由です。`required_keys` は納品に実際に必要な完全要求、`independent_keys` は個別対象・供給・構造入力に由来する要求です。全候補・計算依存・検討した代替は `quantity_results` で確認できます。`completion` は `requirements / selection / delivery` を区別します。探索、永続保存、強制providerの完了は [実行manifest](#設定実行と必要量の照会)で確認します。

`representation` は追跡する粒子人口の指定（`group`・`resolved`・未指定）、適合状態、`issues` の理由と次の作業、代替枝を保持します。群とその成分の混在、構成員を共有する群、要求した表現で供給・後続の経路が揃わない場合は `issues` を確認します。最終到達性は採用した枝の厳密な状態IDで再評価します。役割の同値を確定できない同一収支の記述は `metadata.event_overlap_unresolved` に残ります。数値付き納品で重ねて採用する場合の保留理由は `event_role_equivalence_unresolved` です。[集約状態と経路](#計算と経路)

候補のみ、または個別の `requirements.targets` の依頼は、反応の納品集合が空でも完了し得ます。集合として `requirements.reactions` を要求した範囲に枝がなければ、その理由で未完了です。未生成の採用指定対象は `selection_pending` から辿ります。
## 反応セットと科学量の引渡し

`rgen export RUN --out DIR` は、実行状態が `complete` または `incomplete` の設定実行ディレクトリか、その `run.yaml` を受け付けます。出力先は新規または空のディレクトリです。保存済みの納品反応を `reactions` に、利用可能な必要量を完全要求key別の `quantities` に出力します。対象量は納品反応とその参加状態への必須要求、および `delivery.independent_keys` の独立要求です。独立要求の対象反応が納品集合外にある場合、その枝は `independent_reaction_targets` から辿れます。

受領者用の `delivery.yaml` は、形式 `reactgen-delivery/1`、反応、量、採用した出典を保持します。`source_run` に元結果のSHA-256、探索・選択・納品等の完了、補助公開の状態 `output_publication`、未充足の `unavailable_requests` が入ります。数表を使う曲線は `curve.asset` に同梱表の相対パスとSHA-256を持ちます。量の単位・軸と範囲は `curve.unit`、`independent_variable`、`axis_unit`、`validity` で確認します。点や区間は宣言された適用域と同梱表がともに覆う範囲で使います。条件点のスカラーは値・単位・条件を、NASA7の熱関数は `model` を読み取ります。Pythonの `reactgen.delivery.read_delivery(Path(DIR))` は公開schema、曲線と採用出典の整合、同梱表の完全性を検証します。[引渡し形式のschema](../src/reactgen/delivery.schema.yaml)

粒子群については、既知の構成状態を同梱します。構成が完全と確認された群は `complete_membership_record` と `membership_source` から根拠を確認できます。構成状態の同梱は供給粒子や納品反応を増やしません。

引渡しが成立した場合、元の実行が完了なら終了コード0、部分納品なら1です。必要な表を読み込めない、または解析時のハッシュと一致しない場合は終了コード2で、受領者用の出力を確定しません。元の正規結果では、解析時点での採否と根拠を引き続き確認できます。数表と引用を含めた引渡し先での利用条件は、渡す資料ごとに確認します。[出典・配布条件](source_license_policy.md)

## 計算と経路

### 衝突条件と保存する量

衝突比較は、整数量論で入射二粒子を持つ各気相枝の条件に対して行います。入射対を指定した場合、対応しない枝の必要条件は適用外です。未知相では同定の作業を示し、元素・電荷・核種の収支は独立して保持します。[必要条件の根拠と限界](reaction_judgment_matrix.md#保存則状態対応端点差と衝突条件)

`input.conditions` と `pathways.conditions` には束縛した完全状態IDが入ります。`collision_energy_eV` と座標系を直接指定する方法と、`collision_pairs` で対ごとに `projectile_state`・`target_state`・エネルギー・座標系・任意の `target_at_rest` を指定する方法があります。単一条件と対リストは排他的で、同じ二粒子の組は一件です。実験室系では入射側・静止標的と換算に必要な質量を確認します。単一衝突エネルギーを省いた電子・イオン衝突では、該当する入射エネルギー欄を実験室系として参照できます。`inputs[].input` は使用した入力欄を指します。対リストでは `conditions.collision_pairs[N].collision_energy_eV` です。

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

`pathways.seeds` と `conditions` は実供給と解析条件です。到達性は全反応物の支持を求めるAND深さで、各モードの `state_layers`、`reaction_layers` に保存します。`producer_ids` は到達グラフ内の全生成枝、`primary_producer` は最小深さの代表、`default_target` は既定表示対象です。同じ深さの代表は供給までの支持の強さで選びます。

| モード | 到達性へ適用する判定 |
|---|---|
| `candidate` | 保存則の反証を持つ枝を除外 |
| `conditioned` | さらに過程と同条件のエネルギーの反証を適用。存在支持・基底アニオンの束縛に反証を持つ参加状態により枝と供給を除外 |
| `view --checked` | 条件付き照会において保存則・過程・衝突エネルギーの必要条件が `pass` の枝を使用。未同定の状態は枝と供給から除外 |

`excluded` と `unresolved` は保存判定を参照します。参加状態への参照は `{state, assessment, proposition}` です。供給の除外は `excluded_seeds` に記録します。同定不足の `unconfirmed_states`、存在支持・束縛の反証や未確定を示す `state_claims` は、候補の分光・存在・束縛を別々に追うために使います。`--checked` で使うのは宣言した状態範囲の同定と保存判定です。係数の利用可否と文献支持は、各枝の独立した評価を参照します。

`pathway` と `network` は、範囲と反応フィルターで選んだ反応集合内で支持を照会します。`--seed` はこの照会の供給の置き換えで、`seeds` と実効供給 `effective_seeds` を出力に記録します。`--target STATE --via REACTION_ID` は指定枝の対象種の正味生成を確認し、その対象を使わずに全反応物を支持する前段を辿ります。指定枝が選択外の場合と、選択内で共反応物が未到達の場合は異なるエラーです。上限で未展開の明示式を使った場合は `skipped_requested_expansions` に枝・探索深さ・理由を保持します。追加した選択条件はHTMLの `reaction_selection`、PNGの `reactgen.pathway_query.selection` にあります。[補助表と図](#補助表図)

### 集約と成分を切り替える場合

`--level-resolution group` と `--level-resolution resolved` は、量論・過程・役割・安定化を揃え、同じ範囲に重なる枝を選びます。集約枝を個別枝へ置き換えるには、選択した個別枝で確認済みの全範囲を覆えることが必要です。部分的な構成員の確認や役割の不明な枝は、理由とともに出力へ残ります。群に反証があり有効な個別枝がある場合は、その個別枝を使います。`level_resolution_reason`、`level_resolution_coverage` と経路・DNTの対応情報から確認します。保存済み納品で指定した人口表現を更新する場合は設定を変えて実行します。[納品判断](#完全要求と納品の保存)

## 判定と数値利用

`states[].assessments` と `reactions[].assessments` は、表示グループ名をキーに保存した科学判定です。各判定の `proposition` と `scope` が何を評価したかを示し、`verdict` は `pass / fail / unknown / not_applicable` のいずれかです。`basis` と `message` から根拠を、`requirements` と `dependencies` から必要作業と参照先を辿れます。`record_inputs` がある場合は、判定で使った原記録の対象・量・記録ID・`record_ref` を示します。

| 表示グループ | 枝や状態の `proposition` と評価範囲 |
|---|---|
| `conservation` と `consistency` | 反応の `element_charge_conservation`、`equation_consistency`、状態の `state_representation_consistency`。収支と対象・式形の整合 |
| `identity` と `state` | `state_identity_resolution`、`state_existence_support` と、反応側の `participant_state_identity`、`participant_state_support`。同定と存在支持は独立 |
| `electron_binding` | 気相基底アニオンの `ground_anion_electron_binding` と、反応側の `participant_ground_anion_electron_binding`。対象がなければ適用外 |
| `thermochemistry` | 状態の `thermochemical_representation_availability` は、審査された熱化学表現の有無。反応は比較対象に応じて `elastic_internal_energy_identity`、`ionization_threshold_lower_bound`、`penning_energy_requirement`、`ground_anion_electron_binding`、`charge_transfer_energy_defect_consistency`、`reaction_energy_relation` を持つ |
| `energy` と `energy_comparison` | `collision_energy_necessary_condition`、`collision_energy_condition_across_compared_evidence`。名目条件と根拠間・宣言幅を含む比較 |
| `reaction_evidence` と `kinetics` | `channel_evidence_support`、`rate_coefficient_availability`。当該チャネルに対する資料支持と指定条件での係数利用 |

採否の `output.selection.verdicts` と `--require PROPOSITION=VERDICT` は `proposition` を指定し、`--judgment` は表示グループを指定します。採否で指定できる命題名は実行した判定から決まります。条件に該当する枝が空でも、命題指定と納品の結論を確認できます。表面の `equation_consistency` は壁指定と気相側の式形を照合するため、表面を含めた収支には表面種と量論の情報が必要です。[科学的な適用範囲](reaction_judgment_matrix.md)

`requirements[]` は `responsibility`・`target`・`quantity`・`reason` を持ちます。利用者が入力できる条件は `responsibility: user_inputs` で確認します。参加状態の集約は `dependencies` の `[state_id, assessment_key]` を参照します。状態の存在支持では、電子以外の参加状態に反証があれば `fail`、反証がなく未確定があれば `unknown` です。アニオンの電子束縛に使ったEAは `record_inputs` に残り、`records --quantity electron_affinity_eV` の `assessment_uses` から辿れます。

### 名目条件と根拠の比較

`energy` は指定した衝突条件の必要条件です。量として一点を選べない場合も、同じ条件で比較可能な完結点値から、すべてで成立なら `pass`、すべてで不成立なら `fail`、判定が分かれれば `unknown` を保存します。比較だけが成立する場合、単一の余裕は空欄で、比較値は `alternatives` に残ります。一定の入射条件を束縛できた場合も、余裕を求めるには対応する全内部差が必要です。

`energy_comparison` は、採用条件に合う複数の完結点値、または適用できる単一記録の端点差の宣言幅を比較した場合に保存します。幅を使った余裕は `collision_energy_margin_declared_lower_eV / collision_energy_margin_declared_upper_eV` に原記録とともに残ります。複数寄与の計算系列が確定する場合は `calculation_report_sha256` と `calculation_stage` を辿れます。組合せが未確定の資料が残る場合、名目判定は `unknown` とし、比較できた値と出典選択の作業を示します。幅を含めると境界をまたぐ場合は `needs --detail` に根拠を再評価する作業が出ます。比較は保存した根拠内の判定感度を表し、統計分布や信頼水準は別途評価が必要です。[JCGM 100:2008 §5.2](https://doi.org/10.59161/JCGM100-2008E)

名目と根拠比較の両方の成立を抽出する場合は `--require collision_energy_necessary_condition=pass --require collision_energy_condition_across_compared_evidence=pass` を使います。比較を保存していない単一点の枝には、名目条件の指定だけを使います。[選択と表示](#補助表図)

### 元の数値量と利用目的

`quantity_results` では、元の記録の適格性と、指定した用途の結果を別々に読めます。例えば `rate_coefficient` の結果は `status`、選択した `dataset_id/kind`、`value/unit`、`estimated`、`requirements`、`reason` を持ちます。状態は `available / needs_input / needs_transform / unavailable / conflict / not_applicable` です。収支の反証で係数利用が `not_applicable` でも元記録を保持します。

`datasets[]` は元の量ごとの保存評価で、`kind` と `observable` が速度係数・断面積・確率・エネルギー移行係数等の量と意味を指定します。`valid / invalid / out_of_range / needs_input / reference_only / unreviewed / unavailable / conflict` から元記録の評価を、`disagreements` から競合する記録を確認できます。曲線として `valid` な断面積の点値欄は `null` です。点列・表・軸と適用域はevidence、携帯用の数表とハッシュは[引渡し](#反応セットと科学量の引渡し)で確認してください。明示のゼロは有効値です。正の値が数値表現の範囲を超える場合は `unavailable` となり、`external_models / numerical_evaluation_range` を残します。

`kinetics` は同じ係数利用の結果を判定へ投影します。利用できる速度係数があれば `pass`、提供された元量の評価がすべて `invalid` または `out_of_range` なら `fail` です。適用外や未確定を含む詳細は各要求を見てください。分布積分や流束換算を必要とする場合は用途側に作業が残り、独立した直接係数が利用できる場合はその値を保持します。運動量移行断面積から反応係数を求めるには、対応する反応衝突の量も必要です。

数値原記録は `reaction_target` に正規の物理チャネル、`declared_target` に明示された原対象を保持します。同じ科学IDを別対象へ割り当てた場合は入力不整合です。同一対象の競合や拒否も原宣言を保持し、親記録が停止したofferと別の独立した適格offerを区別します。入力語彙と適格性の前提は[記録形式](registry_data_guide.md#反応とdataset)、選択結果の検査は[保存結果の整合](#保存結果の整合)を参照してください。

### エネルギー移行係数

`energy_transfer_coefficient` は `eV*m3/s` で、反応係数と独立した完全要求です。内部から全並進への正味流入は `internal_to_translational_energy_transfer`、第1人口から第2人口への並進移行は `projectile_to_target_translational_energy_transfer` で指定します。並進移行の直接資料では、ビーム・静止標的の役割と座標系、または二温度と `two_maxwellians_common_bulk_velocity` を照合します。足りない分布や二次条件はこの量に記録します。

内部から全並進への導出は、第三体・表面・安定化の宣言がなく、解像済みの中性二体で一方の内部状態変化と相手の保持を確認できる場合に適用します。内部エネルギーが増えない枝について、全内部差と直接の二体反応係数を使います。保存される `operation` は `isolated_binary_nonradiative_internal_transfer` です。`inputs` と `dependency_requests` は端点差・反応係数の完全要求を参照します。方向を指定しない等エネルギーの極限や係数0は0になり、方向宣言に反証がある場合はその理由を保持します。[現行モデルと式](reaction_judgment_matrix.md#エネルギー移行係数の物理モデル)

同一の定義・適用条件の直接資料と導出値は、実際に使った資料で採用方針を比較します。導出は `only` の全入力制約と `prefer` の最下位入力順位を使います。直接値の宣言幅または点と導出の点を照合し、同順位で異なる場合は選択を求めます。比較の相対許容差は `1e-9`、絶対許容差はゼロです。導出の入力を固定する場合は端点差と反応係数それぞれに採用方針を指定します。

## 数値の採用要求

`data_selection` は読み込んだ資料から数値・表現を選ぶ方針です。量を評価する依頼は `requirements` またはPythonの完全要求へ指定します。実際に使った方針は、`quantity_results` の該当要求の `selection_policy` で確認できます。原記録IDと `record_ref` は `rgen records` から辿れます。

| 適用順 | 入力 | 対象 |
|---|---|---|
| 1 | `data_selection.requests[]` | `request` と `selection` の組。定義、関連状態、条件、参照を含めた同じ完全要求に適用 |
| 2 | `data_selection.targets.<正規対象ID>.<量>` | 指定した状態または反応の同量 |
| 3 | `data_selection.quantities.<量>` | 全対象の同量 |

完全要求の条件・対象は量照会と同じ規則で正規化します。定義を省略した要求は定義未指定の要求に一致します。二つの異なる方針を同一の完全要求へ指定すると入力エラーです。

| 方針の項目 | 選択規則 |
|---|---|
| `mode` | `prefer`（既定）は `methods → providers → collections` と各リスト内の順で比較。リスト外はその軸の共通の後順位。 `only` は指定した全軸を満たす資料に限定 |
| `use` | `reviewed`（既定）、または `checked_calculation`。後者は原本と量固有のモデルを照合できた計算値も候補に加える。[計算値の受入](computation_design.md) |
| `methods` | `measured / evaluated / calculated / estimated / unknown` のリスト |
| `providers` と `collections` | 原記録の `provenance` にある識別子のリスト |
| `record` | 数値datasetのID、独立状態記録、または直接の反応量を持つ記録。共通の原記録IDを区別する場合は `record_ref` |

`only` には少なくとも一つの軸か `record` が必要です。個別記録の固定には対象別または完全要求別の方針を使います。既知providerの表記は選択時に共通化し、未知識別子とrecordは完全一致で比較します。NISTの機関名だけでは個別DBを決めず、明示したSRD番号を使います。原宣言と出典は保持します。

採用方針の対応量は、状態では `enthalpy_formation_eV`、`ionization_energy_eV`、`electron_affinity_eV`、`excitation_energy_eV`、`proton_affinity_eV`、`gas_basicity_eV`、`mass_amu`、`polarizability_A3`、`dipole_moment_D`、`collision_radius_A`、`thermochemical_model`、`structure_identity` です。反応では `rate_coefficient`、`cross_section`、`sticking_coefficient`、`energy_transfer_coefficient`、`state_energy_difference_eV`、`delta_h_standard_eV`、`delta_g_eV`、`threshold_eV`、`electronic_barrier_eV`、`zero_point_corrected_barrier_eV` です。存在支持の範囲への採用指定は未対応です。原記録の `delta_e_eV` と `delta_g_standard_eV` は、それぞれ要求名 `state_energy_difference_eV` と `delta_g_eV` に対応します。

採用できる資料は同じ対象・定義・条件・資格から決めます。数値記録の順位比較は同じ `kind / observable`、速度係数では同じ次数の代替内で行います。非重複の適用域は条件による絞り込みの対象です。同順位の適格資料が不一致なら `conflict` を返し、明示優先で採用値が決まった場合も `disagreements` に差を保持します。範囲外・不正の資料を外した後の代替と、優先資料の条件が未入力の場合は区別します。

端点差では、指定した優先軸に適格な直接量が一致すれば直接量を優先します。一致がなければ直接量と独立した導出値の比較が続きます。明示した直接量の `only` と固定 `record` はその直接記録に作用します。導出が使うIE・EA・準位差や質量は、各完全要求へ方針を指定します。NASAから標準ΔH・ΔGを導出する場合も、`only` は全構成元、`prefer` は最下位の寄与資料の順位を使います。[保存結果の整合](#保存結果の整合)

例えば、同じ枝の0 K参照差と全内部差の資料を別々に固定する場合は、次の形で対象の反応IDと記録を指定します。

```yaml
data_selection:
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

## 熱化学値と出典

`quantity_results` では、各熱化学量を完全要求別に読みます。`assessments.thermochemistry` の宣言比較や熱化学表現の判定とは独立です。エネルギー単位は反応式1回あたりのeVです。

| 要求量 | 意味と保存条件 |
|---|---|
| `delta_h_eV` | 形成量の共通参照における生成物−反応物差。参照温度は `delta_h_reference_temperature_K`、宣言圧が共通の場合は `delta_h_standard_pressure_Pa` |
| `delta_h_standard_eV` | 指定温度の標準反応エンタルピー。使用条件は `delta_h_standard_temperature_K` と `delta_h_standard_reference_pressure_Pa` |
| `delta_g_eV` | 指定標準状態のGibbs反応エネルギー。使用条件は `temperature_K` と `standard_pressure_Pa` |
| `equilibrium_constant_number_density` | 標準Gibbs反応エネルギーから導く数密度形平衡比。使用条件は `temperature_K`、`standard_pressure_Pa`、密度次数 `equilibrium_constant_density_power` |
| `proton_transfer_delta_h_eV` と `proton_transfer_delta_g_eV` | 対応する気相共役対のPA差とGB差。参照温度は各 `proton_transfer_delta_h_reference_temperature_K`・`proton_transfer_delta_g_reference_temperature_K`、GBの標準圧は `proton_transfer_delta_g_standard_pressure_Pa` |

`available` は有限値と使用条件、`needs_input` は利用者の条件不足、`unavailable` は資格・対象・参照の不足や競合、未対応モデル、数値表現限界などを表します。保存モデルの温度範囲を外れた場合は `out_of_range` で値は `null` です。保存則で反証された式は `not_applicable`、核種収支が未確定の式は同定作業を伴う `unavailable` です。理由と必要作業は各量の結果から確認します。

形成量から求める差は、正味量論に寄与する全粒子の共通参照ごとに比較します。適格な参照が複数あり値を選べない場合は、`alternatives` に参照・値・原記録が入ります。個々の形成量は `rgen records RESULT --target STATE_ID --quantity enthalpy_formation_eV` で確認します。[形成エンタルピーの参照](registry_data_guide.md#形成エンタルピーの参照)

標準ΔH・ΔGには、指定温度で使える熱関数または同じ枝・向き・温度・標準圧の審査済み反応量を使います。NASA7の点評価は全参加種で共通の標準圧ごとに比較します。明示した標準反応量の `record` は、標準圧未指定ならその記録の宣言圧を使います。熱化学の標準圧は参照圧で、装置の運転圧に対応する共通入力欄は現行版にありません。[条件と参照](core_design.md#条件と参照の適用)

数密度形Kは `log K = −ΔG°/(kBT) + Δν log(p°/(kBT))` をまとめてから指数化します。密度の単位はΔν=1で `m-3`、−1で `m3`、0で `dimensionless` です。電子と表面を含まず、明示された気相基底状態が量論上すべて打ち消される恒等枝は、ΔG=0・K=1となります。その場合Kは密度次数0だけを保持します。電子衝突の標準ΔG・Kは現行の熱平衡モデルの適用外として `unavailable` です。表面反応全体の熱化学には表面側のモデルが必要です。これらの量を逆反応係数や運転条件での反応方向に使うには、別の計算が必要です。

状態の `proton_affinity_eV`・`gas_basicity_eV` は `DataRequest.related_state` で共役酸を指定できます。PAは温度、GBは温度と標準圧で照合します。適格な対と物性記録があれば、入射エネルギーの有無にかかわらず差を保存します。候補外の共役酸の同定根拠も `record_refs` に残り、採用数値の参照と区別できます。[NISTの定義](https://webbook.nist.gov/chemistry/ion/)・[IUPACのPA定義](https://goldbook.iupac.org/terms/view/P04907)

### 量の定義と独立した反応エネルギー

元資料の `Property.definition` から、IE・EAの `atomic / adiabatic / vertical`、励起の各成分、閾値の `channel_threshold / appearance_energy`、端点差の `products_minus_reactants` を確認します。出典、資格、原宣言、明示した不確かさ・条件はevidenceに保存します。適合する対象と定義を選んで使うため、元の量がeVであることだけでは相互に代用できません。入力フィールド・原IDの名前空間・再取得内容の比較・資格の意味は[科学記録の形式](registry_data_guide.md#科学量の定義と反応エネルギー)が正本です。

`records --quantity state_energy_difference_eV` の `energy_role` は、同じ端点の直接差 `direct`、D₀・IE・EA・準位差・形成量などの導出資料 `derived`、計算への使用が記録されていない `declaration` です。`energy_uses` から採用値・代替値と符号付きの使用係数を辿れます。直接量を固定する場合は `direct` の記録を選びます。同じ反応の有限温度量は、0 K差や断熱電離差とは異なる定義で保持します。

## 補助表・図

### 対象範囲と選択

`view` の既定範囲は納品判断がある結果で `delivered`、直接解析の結果で `candidates` です。`needs` の既定範囲は納品判断がある結果で `requested`、直接解析で `candidates` です。`requested` は `delivery.coverage` の対象範囲、`delivered` は `delivery.reaction_ids` の納品枝、`candidates` は全候補です。納品判断が存在しても、その納品枝が0件なら空集合です。

| オプション | 選ぶもの |
|---|---|
| `--family`・`--process` | 衝突区分、宣言過程または保存した重粒子準位移行の分類 |
| `--require PROPOSITION=VERDICT` | 指定した命題と結論を持つ枝 |
| `--require-available QUANTITY` | 定義・関連状態・明示参照を指定しないCase基準点の完全要求で、量が `available` の枝 |
| `--level-resolution group/resolved` | 確認済みの群と成分の重複に対する表示上の選択。[集約と成分](#計算と経路) |
| `--judgment KEY` と `--verdict` | 判定表の表示グループとその結論。`--verdict` は `--kind csv --judgment KEY` と併用 |

反応条件を複数指定した場合はすべてを満たす枝を選びます。反応選択のオプションは `csv / energy / judgment / pathway / network / dnt` と `needs` で使えます。到達性は選択済みの反応集合内で求めます。[計算と経路](#計算と経路)

### 表と図の出力

`rgen view RESULT --kind csv --scope candidates` は正規CSVを再生成します。全候補の一覧は `states.csv` と `reactions.csv`、個別判定は反応の `judgments/KEY.csv` と状態の `judgments/state-KEY.csv` です。状態の存在支持は `judgments/state-support.csv` です。納品表の既定出力先は `selection/delivered/` でファイル名に `.delivered`、フィルター付きの表には `.filtered` が付きます。候補側のフィルター付き出力先は `selection/` です。表は状態・反応の `id` で対応し、絞り込みで0行の場合もヘッダーを保持します。`--out DIR` で出力先を指定できます。

| 出力 | 読み取る内容 |
|---|---|
| `judgments/energy.csv` | 入射対、入射値と座標系、重心系値、端点差、余裕と根拠。役割未確定の場合は `collision_entrance` に入射側の状態、入力欄は `collision_input` |
| `judgments/reaction_evidence.csv` | 当該チャネルを支持する保存判定・理由・資料根拠。閾値の原値・定義は出典側を参照 |
| `judgments/thermochemistry.csv` と `judgments/kinetics.csv` | 宣言に関する判定と熱化学値・参照条件、または係数利用・元記録に関する判定と不足 |
| `reaction_quantities.csv` | `evidence.observable_records` のうち、過程・安定化も一致する標準反応量と経路障壁の原記録。温度・標準圧または経路・向き、定義、審査、出典ごとに一行 |
| `--kind energy` | 照合済み入射対ごとの重心系余裕のSVG。点を描いた枝数と照合した枝数を区別し、計算できなかった枝は判定表から辿る |
| `--kind judgment --judgment KEY` と `--kind reaction --reaction ID` | 判定一種の衝突区分別集計のSVG、または一反応の量論と参加状態のSVG |
| `--kind pathway` と `--kind network` | 経路のPNG、保存結果を検索・閲覧するオフラインHTML。 `--target`、`--seed`、`--checked`、`--via` はこの二つで使用 |
| `--kind matrix` | 状態の行と反応の列から参加関係を確認するPNG。8000列を超える場合はページ画像とHTML索引 |

図の既定出力先は `graphs/` です。経路画像の `reactgen.pathway_query.blocked_direct_producers` は、保存判定の反証と未到達の共反応物を区別します。図で電子ノードをまとめる場合も、矢印と量論は反応ごとに保持します。別過程や未割当の量資料は `related_records` として `records` から確認できます。指定経路の障壁は、分離反応物基準・向きが明示された参考量です。[計算の対象](computation_design.md#指定経路の障壁)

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

CSVはBOM付きUTF-8で、ゼロ値と空欄を区別します。対象対がなければ見出しのみ、YAMLは `pairs: []` です。既定の出力先は全候補で `dnt/`、納品で `selection/delivered/dnt/` です。フィルター付きは候補で `selection/dnt/`、納品で `selection/delivered/filtered/dnt/` です。条件は `analysis.reaction_selection` に残り、 `--out DIR` で出力先を指定できます。

## 保存結果の整合

`analyze`・`run`・Pythonの `export.write` は、新規または空の出力ディレクトリへ保存します。`result.yaml` は検証した内容を一回の置換で公開し、CSVは個別に公開します。正規結果の保存後に補助出力のI/Oが失敗した場合、APIの `PartialOutputError`・CLIの終了コード1は正規結果が保存済みであることを示します。入力・実行障害で終了コード2になる場合と区別してください。[設定実行の結果](#設定実行と必要量の照会)

読込みはschemaに加え、有限値、正規IDと参照、対象・条件・原記録・採用方針、量の依存関係、集計と完了の整合を確認します。導出量は、保存済み原記録で量・単位・演算入力・代替値を再照合します。保存時の構造対応と確認状況を保持し、科学計算エンジンや外部取得を起動しません。元の数表からの科学的な再評価は再解析で行い、引渡しに必要な表は[引渡しの境界](#反応セットと科学量の引渡し)で照合します。

`helper_views` の期待SHA-256は正規内容から導いたCSVに一致する必要があります。実際のCSVの欠損や変化は `export.read(..., verify_views=True)` で検出できます。古い補助表は `view --kind csv --scope candidates` で作り直します。正規結果を変更する場合は新しい解析を実行します。YAMLは同一mappingの明示重複キーを拒否し、`<<` の継承は明示値を優先、複数元では先に書いたmappingを優先します。[YAMLのmerge規則](https://yaml.org/type/merge.html)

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

## 設定実行と必要量の照会

設定実行は、Caseの物理条件、揃える量、取得・計算の操作、採否と出力を一つの設定から指定します。設定の書き方と実行例は[通常利用](../README.md#configyaml-から実行する)を参照してください。

| 入力 | 意味 |
|---|---|
| `case` | Case mappingまたはYAMLパス。対象・供給・条件・探索・判定・採用方針 |
| `evidence` | 初期解析へ読み込むRegistry・snapshot・overlayのリスト。資料順位は[採用方針](#数値の採用要求)で指定 |
| `requirements` | `states`・`reactions` の量リストと、`targets` の個別要求。必須で、候補のみの場合は `{}` |
| `providers` | `id / operation / source / inputs / resources / when / enabled` のリスト。並びは実行順 |
| `persist` | 新たに導入した科学記録の永続保存先。初期資料と次回使う資料は `evidence` に明示 |
| `output` | `directory / selection / views`。納品条件は `family / process / verdicts / level_resolution`、任意の図は `network / pathway / dnt` |

`requirements.targets` は `{名前: {target, quantity, definition?, related_state?, reference?}}` です。対象は状態・反応の正規ID、または `case.reactions` の一件に対応する式です。運転条件はCaseに指定し、科学参照は量が消費する `temperature_K / basis / standard_pressure_Pa / electron_convention / electron_enthalpy_eV` を `reference` に指定します。個別要求に運転条件を指定する欄はありません。候補外の状態を量照会だけに使う場合、供給・経路は `input` と `metadata.supply_state_ids` で確認します。

`case.structures` はSMILESまたは `{from: evidence}` を受け付け、ガス・供給・明示式の参加状態へ作用します。後者は `structure_identity` の完全要求で解決し、確認できたSMILESを解析と計算で共有します。解決時は `metadata.input_structure_bindings`、候補に入らなかった対象の原記録は `scientific_records`、未解決は保存入力と不足理由を確認してください。`available` は確認したグラフをモデル入力に使えることを表します。採用の軸は `providers / methods / collections / record` で、数値資格を選ぶ `use` はこの量の対象外です。

### 補完操作と実行記録

現行の `operation` は `acquire`、`compute.endpoints`、`compute.electronic`、`compute.barrier`、`compute.thermal`、`compute.levels` です。`when: missing` が既定で、`always` は適用する既存量にも操作を準備します。`enabled: false` は操作を止め、採用方針は保存資料に別途適用します。取得先の一括file sourceは独立 `acquire` の成果を `evidence` に指定します。[取得能力と原本](data_sources.md)・[独立計算の実行と受入](computation_design.md)

準備できた完全要求はproviderの設定順で処理します。一つのrun内で、同じproviderに対する同一要求と同じ科学入力は、成功・失敗を問わず一度の実行です。構造や親原本が変わると別操作、入力不足が解消されると再準備です。解析へ導入するのは完了snapshotから要求に対応する宣言と必要な依存資料です。採否は採用した枝集合で全反応物の到達性を再確認します。[完全要求と納品](#完全要求と納品の保存)

| `run.yaml` の欄 | 保存するもの |
|---|---|
| `format`・`config`・`inputs` | 形式6、設定と物理入力の原本参照・SHA-256 |
| `evidence`・`evidence_inputs` | 指定した資料のパスと、実際に読んだファイルのpath・SHA-256。初終の資料指紋は `initial_evidence_fingerprint / final_evidence_fingerprint` |
| `providers[].job` | 実行した `operation / payload / resources / coverage`。job内の `coverage[]` に完全要求 `request`、出力slot `output`、要求ごとの科学入力ID `input` を保持 |
| `coverage[provider][request_key]` | providerと完全要求キーから、実行済みの `request / job / output` への対応 |
| `preparation` | 現在の完全要求に対する未解決の準備作業。対象・量が操作能力外なら `not_supported` |
| `artifacts.result` と `artifacts.supplement` | 正規結果と、実行中に導入した資料がある場合の `evidence-supplement.yaml`。いずれも実行内の相対パス・SHA-256 |
| `persistence`・`completion`・`status` | 永続保存の処理と、必要量・採否・納品・探索・永続保存・強制providerごとの完了。実行全体の状態は `running / complete / incomplete / failed` |

取得jobの `payload.local_inputs` には指定原本のパスと実際に消費する相対パス・SHA-256の集合を保存します。対応する `acquisition.yaml` と参照HTTP原本も照合します。準備した内容と実行時の内容が変われば再準備が必要です。実行時に使った宣言は `payload.inputs` と原本の参照から確認します。同じ資料で再解析するには初期資料を同じ内容で用意し、資料を導入した実行では補完snapshotを明示します。[取得の実行と保存](data_sources.md)

各attemptは完全な `request` を持ち、取得宣言が指す状態は `identified_target`、具体操作の出力は `output`、完了snapshot内の原宣言は `records`（0始まり）で追跡します。`produced / not_found / not_supported / failed / identity_unresolved / needs_input` は操作の結果です。`produced` が示す出力宣言の生成と、量としての利用可否はそれぞれ `coverage` と正規 `quantity_results` で確認します。

manifestを渡した `needs` は、保存した現在の未解決作業を `run.preparation` に表示します。絞り込み時は選択した完全要求と依存先に対応する準備が対象です。未入力・非対応などの操作の結論と、科学量の不足率は別に集計します。Pythonの `export.read_artifact` は検証済みの `payload`、正規結果の `path`・`sha256`、manifest経由の実行情報 `run` を返します。`needs.build` の `preparation` へその欄を渡せます。

### 計算報告と完了

計算の実効threads・memory・timeoutと終了状態は `execution.json`、標準出力と標準エラーは別原本へ保存します。`requested_python` は指定したPython、`runtime` は実workerが記録した実行環境です。時間切れなどで途中結果がある場合は `partial_snapshot` で区別します。計算方法、engineを起動しない還元、既定の実行資源、終了時の受入条件は[計算の正本](computation_design.md)を参照してください。

`use: checked_calculation` で数値を利用した場合は `numerical_use` にその方針を残し、元記録の資格を保ちます。`calculation_reports` は必要な検証済み原文をSHA-256で引くmappingです。報告原文にはJSONとYAML入力があるので、直接扱う場合はハッシュを確認して形式を判別します。保存結果の読込みは保存した内容で対象・量・入力・モデルとの対応を検証します。[量ごとの計算受入条件](computation_design.md)

| 終了コード | `analyze`・`run` の意味 |
|---|---|
| 0 | 選択した探索範囲が完了。 `run` では宣言した必要量・採否・納品と、該当する永続保存・強制実行も完了 |
| 1 | 上限・必要量・採否等による通常の未完了、または正規結果保存後の補助出力のI/O失敗。後者は保存した正規結果のパスを表示 |
| 2 | 入力・形式・実行・protocolのエラー、または正規結果が保存できなかった失敗 |

通常の正規結果は `result/result.yaml` です。採否を調べる `view`、不足の `needs`、受領者向けの `export` は結果を共有します。補助出力が途中で失敗した場合は、manifestが保存できた範囲で結果参照と実行の未完了理由を確認できます。[引渡し](#反応セットと科学量の引渡し)・[保存結果の整合](#保存結果の整合)
