# 公開出力仕様：schema 5

正規科学結果は `result.yaml` です。受理する保存形式はschema 5・`helper_view_format: 12`です。完全要求ごとの量評価と、設定実行の納品判断を正規結果へ保持します。schemaの実装元は [result.schema.yaml](../src/reactgen/result.schema.yaml) です。[公開schemaの参照](../schemas/bundle.schema.yaml)・[保存結果の整合](#保存結果の整合)

## 正規結果

| キー | 意味 |
|---|---|
| input | 正規化したgases、supplies、明示structures、任意のreactions、表示name、物理conditions、surfaces、探索limits、screening、data_selection |
| metadata | schema/generator version、証拠のfingerprint、生成範囲、命題の意味 |
| summary | 全候補の件数と判定・数値利用結果の集計。機構全体のready指標ではない |
| states | 全状態候補、同定情報、正規化した証拠、状態の整合と選んだ判定 |
| reactions | 全反応候補、式・過程・transformation、証拠、保存則・式の整合と選んだ判定、計算結果・値、数値利用評価を行った場合のdata_use |
| quantity_results | 正規化した完全要求のkeyをキーとする量評価。要求・採用方針・値と条件・根拠・不足を保持。未要求の量を一律に作らない |
| delivery | 設定実行の単一の納品判断。反応ID、範囲内の採否と保留、人口表現、必要な要求keyと完了。通常の候補解析では省略可能 |
| scientific_records | 計算で使った他反応の関係量と、計算・判定・出典選択で参照した候補集合外の状態記録。原対象・量・出典を保持。マップのキーは格納用で、原記録IDが同じでも記録を分ける。候補外の状態には `calculation_target` を保持 |
| pathways | 実供給・条件、candidate／conditionedの到達性、全producerと代表、除外／未確認の判定参照 |
| helper_views | 一覧と判定別CSVの相対パスおよび期待SHA-256 |

`metadata.generation` は `scope`、`limits`、`stop_reason`、`completion.mechanical`、`completion.attested` と両者の完了結果を持ちます。completeは全実在反応を網羅したことを表しません。入力・出典・乱数なしの同じ計算は同じ結果になります。

`input.screening` は既定と異なる指定を保持します。`families` と `processes` は探索対象で、過程名は全区分に対する名前か `family:process` です。`layers` は実行順を持ち、省略時は `state`、`thermochemistry`、`kinetics`、`energy`、`reaction_evidence` を実行します。省いた判定は `assessments` とその判定別CSVに入りません。明示した必要量は別に評価するため、`kinetics`を省いた係数照会にも`quantity_results`や`data_use`の数値投影が存在し得ます。出典の数値資料と物性・チャネル記録は閲覧できます。省略した任意判定と未要求の量は不足に数えません。`energy`を省いた結果は、その判定の成立を要求する`view --checked`には使えません。指定は経路PNGの`reactgen.pathway_query.screening`とDNT出力の`analysis.screening`にも引き継ぎます。[入力例](../README.md#探索する反応と判定を選ぶ)

`max_depth` は機械生成、明示式、資料由来チャネルが探索に加わる深さに共通です。試行上限内で境界を確認し、実際の新規枝が深さ上限で登録できなかった場合に`unexpanded`を残します。境界状態が選択過程を使い切った場合や既存枝だけを返す場合は、深さだけで未完了にしません。明示式は後続探索の対象外になった場合も個別判定に残ります。

`limits.expand_unresolved_states: false` では、機械生成の入射側に使う気相重粒子を明示供給と、組成仮説を除いた `resolution: resolved` に絞ります。生成物としての集約種や、登録済み粒子を使う資料由来・明示指定の式も候補に残ります。この範囲指定を `input.limits` と `metadata.generation.limits` に保存します。既定の `true` では未解像の気相重粒子も機械探索の入口に含めます。意図して選んだ範囲の外は上限での打切りと区別し、完了状態は選んだ範囲内での結論です。

`input_scope`の`atom / diatomic / central_ligand / formula_only`は式の表現範囲で、物理構造の同定ではありません。formula-onlyでも整数partitionの組成仮説は生成し、実bond切断の同定と区別します。`metadata.generation.trials/unexpanded/gaps`は試行数、上限で未展開の演算・対象、依存／表現未対応を保持します。要求した演算に未対応が残る場合も機械生成を未完了とし、組成側の閉包だけを全体の完了へ昇格しません。`max_atoms`は機械生成の範囲で、既定の実数値をinputへ保存します。

状態は `id, composition, charge, state(kind/resolution/label), phase, structure` で対象を表し、`classes, origin, depth, introduced_by` は生成・表現の情報です。`state_axes` はそこから導いた表示軸です。確認できた構成準位を `members` に保持します。出典の積算範囲は原記録で確認できます。反応は正の化学量論数を持つ `reactants/products`、`family/process`、`third_body/surface`、`stabilization`、生成情報を持ちます。IDは正規化したチャネルから計算し、式と参照先が一致することを検査します。[励起状態の現行の扱い](core_design.md#現行の扱いと制約)

`input.reactions` は明示仮説がある場合に保存し、各要素は正規化した `equation`、`process`、任意の `stabilization` を持ちます。式の粒子から衝突カテゴリーを定め、宣言した過程の式形は科学判定で評価します。同じ候補IDの機械生成・資料由来の枝があれば、その候補を共有します。追加分は `origin: requested` です。反応物が揃った時点で収支と宣言過程の式形を照合し、反証されない明示式の生成物を探索上限内で展開します。資料由来チャネルにも同じ照合を適用します。物性値や指定条件に依存する判定は、生成物を探索対象にするかの判定と分けて、保存後の条件付き経路に反映します。探索の外に残った明示式も評価対象として保存するため、全件数は探索上限を上回る場合があります。式にだけ現れる粒子は明示供給に含まれず、指定した枝への到達は経路照会で判定します。

非原子の未同定生成物は`state.kind: composition`と`resolution: lumped`で表し、既知ground／isomerへ無言統合しません。`transformation`は親／collider、移動group・qG、graphのmap／edit等の実対応を持ち、同じ式の別解釈はalternativesに保持します。生成履歴だけでなく、この対応を宣言変換の検査に使います。外部feed classは供給にせず、`metadata.supply_state_ids`は明示input由来の状態だけです。

## 完全要求と納品の保存（形式12）

`quantity_results[DataRequest.key]`は一つの完全要求の結果です。要求keyは正規化後の対象・量・定義・関連状態・条件・参照から決まり、量名や対象だけから要求を推測しません。省略されたCase条件は、その量が実際に使う欄だけを要求へ束縛します。明示した科学参照を運転条件で上書きしません。

Python APIの`Evaluation.quantity_results`は型付き`QuantityResult`を保持します。公開辞書は`quantities.assess`または各結果の`document()`で取得し、返却辞書の変更は元結果へ届きません。`Evaluation`は分析時の条件・採用方針・科学記録集合のfingerprintを保持します。別の記録集合との組合せは再解析が必要です。同じ方針で別の適用点を照会すると別keyの要求結果になり、基準点の反応表示や命題は変わりません。異なる`DataSelection`を渡した照会結果は返しますが、その分析の`quantity_results`・原記録アーカイブ・投影・`delivery`には保存しません。異なる採用方針を保存する場合は、その方針を指定した新しい`Case`を分析します。

`DataSelection`の量・対象別の方針mappingは読取り専用で、入力した辞書を後から変更しても分析へ影響しません。Pythonで方針を変更する場合は`DataSelection.from_document(...)`や`dataclasses.replace`で新しい方針を作ります。入出力には`Case.document()`・`DataSelection.document()`を使い、返された通常の辞書を変更しても元の分析は変わりません。

このmappingには利用者のgoalに加え、判定・計算や物性の出力投影が必要とした完全要求も入ります。納品の必須量は`delivery.required_keys`で区別し、mapの全項目や全代替要求の充足を納品条件にはしません。

| 欄 | 意味 |
|---|---|
| request | 完全な`{target, quantity, related_state?, definition?, conditions?, reference?}`。保存keyと一致する正規要求 |
| status / value / unit / conditions | その量の利用可否、使える値・単位・適用点または参照。数値の利用と状態の存在は別 |
| selection_policy | 当該対象・量に実適用した採用方針。指定がなければ`{}` |
| selected_record_refs | `available`の値・表現で選択した原記録への参照。未確定の場合は空配列 |
| record_refs | 選択、比較、代替、未審査・関連資料等で引用した全記録への参照。選択記録に限定しない |
| requirements / reason | 対象・量・担当作業を伴う不足と理由。データ依存は完全な`data_request`を保持 |
| dependency_requests | 演算に実際に使った他の量の完全要求。同じmapping内の結果へ結び、利用者の追加必須量にはしない |
| alternative_state_ids | 構造入力の同定が未確定な場合の、競合する構造付き状態ID。計算値の別案とは区別する |
| inputs / operation / alternatives等 | 計算を行った場合の演算、使用値・原記録・条件、比較できる別案 |

全引用記録と必要な原計算報告は、状態・反応のevidenceまたは`scientific_records`・`calculation_reports`から辿れます。量照会のためだけの状態を供給や経路へ加えません。`selected/data.yaml`は正規結果の量評価を投影し、別の採用判断を行いません。反応内の`thermochemical_calculations`・`data_use`は、Case条件で評価した量を既存の表・図へ渡す投影です。別条件・別参照の要求結果は要求keyで区別します。

量の`definition`は比較する資料を限定します。同じ定義に属する資料の競合、条件の不足、変換待ちを「定義不一致」へ読み替えず、その量を評価した処理の結果と必要作業を保持します。

`delivery`は`reaction_ids`、`excluded`、`coverage`、`representation`、`required_keys`、`selection_pending`、`completion`を持ちます。`coverage`は構造的な対象範囲の各反応を、納品・除外・保留・代替表現への置換として理由付きで記録します。`required_keys`は納品で実際に必要な`quantity_results`のkeyで、検討した全代替要求をAND必須にはしません。`completion`は`requirements / selection / delivery`を分け、runnerの完了も同じ判断を使います。探索・永続保存・強制providerの完了はrun記録で別に確認します。

`representation`は要求した`group / resolved`または未指定、適合状態、`issues[]`の未確定理由と`next_action`、`alternative_reaction_ids`を保持します。これはモデルで追う粒子人口の表現です。群の構成員が判明しても、群供給の成分配分や係数の重み付けを推定しません。`resolved`で群供給や群だけを使う後段が残る場合、`group`で成分人口を重ねる場合、同じ枝に群と成分がある場合、既知の構成員を共有する複数群がある場合、数値集合で群・成分が混在したまま表現を未指定にした場合は未確定です。候補・代替枝は正規結果に残し、納品にない枝を欠落資料や新しい物理遷移へ読み替えません。最終到達性は採用した集合の厳密な状態IDで計算します。

候補のみの依頼や、独立した`requirements.targets`の量照会は、反応の納品が空でもその依頼を完了できます。集合として`requirements.reactions`を要求した範囲に反応がない場合は、その範囲が空である理由で未完了です。いずれも全実在反応の網羅や、未指定のモデル入力の充足は意味しません。

## 計算と経路

各反応の`conservation`は`element_charge_conservation`、`energy`は`collision_energy_necessary_condition`です。後者は整数量論・入射二粒子のeventと、その条件に対応する端点energyの名目必要条件です。分数量論の熱化学差を単一衝突へ無言で換算しません。COM値に役割を併記した場合はそのpairへの条件として扱い、未指定COMへmass／役割を追加要求しません。

外部記録の明示された非気相状態を含む式は、気相COM判定の対象外です。該当する入射条件で状態の相が未同定の場合は、相の同定に必要な作業を示します。元素・電荷・核種の収支は独立して保存します。

`thermochemical_calculations`は要求されたΔH/G/Kと、`state_energy_difference_eV`、`collision_energy_margin_eV`、適格な場合の`proton_transfer_delta_h_eV/proton_transfer_delta_g_eV`を持ちます。成功値の`operation`は演算、`inputs`は実使用record／quantity／係数または上流計算／条件を参照します。`alternatives`は完備した別案の値・演算・入力と採否です。参照・定義の互換性を確認してからsource順位を使い、未採用の値の相違を消しません。

`energy`判定は二体衝突の端点差とエネルギー余裕を使い、その量を投影します。`thermochemistry`判定は対応する過程の宣言値を比較します。標準H/G/K・プロトン移動のPA・GB差は、明示要求の量評価から投影します。ペニング電離を含め、入射条件を使う命題は同じ入射対の照合を使います。指定外の入射対に対するペニング判定は適用外です。準位差と電離エネルギーの宣言比較は、同定した端点と参照条件に基づく命題として根拠とともに保持します。必須の過程整合で必要な励起・失活の符号付き準位差は `energy` を省いた実行でも保存することがあります。

審査範囲 `state_membership_complete` で一方の反応側にある一つの集約種の全構成員を確認でき、各構成員の0 K値が得られるときは、`state_energy_difference_lower_eV` と `state_energy_difference_upper_eV` に端点差の範囲を保存します。群の宣言と各構成員の計算根拠を記録します。二体衝突で複数の出口粒子を持つ場合、入射エネルギーが上限以上なら全構成員で必要条件が成立し、下限未満なら全構成員で反証されます。その間では実際に参加する構成員を特定する必要があります。単一点の端点差とエネルギー余裕は空欄で、構成員の人口や分岐は計算しません。

端点差の代替値は `state_energy_difference_eV` に残します。差を選べない場合、残余エネルギーには採用に必要な作業を示します。二体衝突で出口の物質粒子が一つの枝は、`stabilization: isolated` なら重心系の余剰がゼロ、`radiative` なら光子と生成物の反跳に使える正の余剰を要求します。`collision_energy_margin_eV` は同じ端点差を引いた余剰です。放射の選択則と強度は別の根拠を要します。安定化の宣言がなければ交換条件の確認を求めます。第三体を介す場合は交換モデルが必要です。計算できる端点差は独立して保持します。適用外など作業を伴わない `unavailable` は正規結果で理由を確認できます。 [放射会合の一次研究](https://doi.org/10.1093/mnras/sty753)

準位と電荷段の差を合成するときは、同じ換算係数を持つ原単位の宣言値から符号付きの和を求め、eVへ換算します。これにより、近接した分光準位をそれぞれ換算してから差を取る際の桁落ちを抑えます。重心系エネルギーと端点差が数値表現で一致するか、隣接する浮動小数の場合は、丸めの範囲として `collision_energy_margin_eV` をゼロにします。元の両エネルギーは保存し、判定と経路で同じ残差を参照します。この規則は数値演算の丸めだけに適用します。

準位差を加えて作った0 K生成量は、元の基底生成量と準位差を適格な記録に照合できる場合、その原単位の値・参照・係数で端点差を合成します。同じ符号付き原記録に帰着する見積りは一度比較します。合成した結果の `inputs` には実際に使った係数付きの原記録と、派生宣言を辿る係数なしの `derived_formation_record` が入ります。出典に残る6桁丸めの派生記録も、元の演算との一致を確認できれば同じ扱いです。対応が確定しない派生記録は宣言された値と適用条件で扱います。

初終の対応が得られた準位移行は、`level_gap_1_eV` 等に粒子別の差を持ちます。番号は初状態ID、終状態IDの順です。`inputs` の `operation: level_state_pair` が `initial` と `final` を指し、数値の項が使用記録と係数を指します。相殺後の衝突全体が一つの準位移行と一致する場合、採用済みの `state_energy_difference_eV` を参照します。正の差は励起方向、負の差は失活方向です。数値が不足する場合は同じ計算に不足理由を残します。

複合衝突の `state_energy_difference_eV` を粒子別の準位差と残りの端点差から合成した場合、`operation` は `level_gaps_plus_remaining_endpoints` です。`inputs` に粒子別の計算への参照と、残りの端点差に使った記録が入ります。

機械生成では非基底準位間を `level_transfer`、解離と準位移行の同時変換を `dissociation_with_level_transfer` として保存します。重粒子の `dissociative_detachment` は分割・相手粒子・放出電子を `transformation` に持ちます。採用指定の対象には正規結果に対応する反応IDを使います。

明示核種を持つ中性ラジカル原子と中性閉殻分子の終端単結合同位体交換は `isotope_exchange` です。`transformation` に原子対応と結合編集を保存し、同じ候補の別の有効な原子対応も保持します。

会合電離 `associative_ionization` は、中性粒子二つを入口とし、一価陽イオン一個と電子一個を出口とする整数量論を照合します。過程整合と、指定条件でのエネルギー可否や文献による反応支持は個別に保存します。局所結合編集を要する過程では、量論と参加粒子の照合に加え、`transformation` の原子対応と編集を再生します。編集だけでは過程整合を確定しません。

衝突誘起解離の `graph_edit` では、`parent` と `fragments` に対する結合編集・原子対応を再生します。`collider` と `collider_product` は別に照合します。昇降を宣言した重粒子の準位移行では、符号付き `level_gap_1_eV` を参照して宣言との整合を判定します。基底と励起の順序が使える場合は、差の値がなくても方向を判定できます。両端が励起準位で差の符号が決まらない場合は、方向も未確定です。

PA差は同温度のΔH、GB差は同温度・標準状態のΔGです。0 K端点差、垂直IE／EA、appearance、統計不確かさを同じenergy閾値へまとめません。新しい比較は名目点値モデルで、真値の包含保証ではありません。未同定nuclideやunboundとの競合を0や成功ラベルで補いません。

PA差とGB差は照合した気相共役対への独立した計算です。衝突エネルギーが未指定または当該枝に適用できない場合も、適格な共役対と物性記録があれば値を保存します。

PA差とGB差の参照温度は、それぞれ `proton_transfer_delta_h_reference_temperature_K` と `proton_transfer_delta_g_reference_temperature_K` に保存します。GBの標準圧は `proton_transfer_delta_g_standard_pressure_Pa` です。適格な出典の組が競合すると、計算を `unavailable` とし、採用作業と符号付きの代替入力を保持します。値を選択した場合も他の完備した案を辿れます。

`pathways`は`seeds/conditions/scope/unconfirmed_states`と二つのmodeを持ちます。各modeの`state_layers/reaction_layers`はAND深さ、`producer_ids`は到達グラフ中の全生成枝、`primary_producer`は一代表、`default_target`は表示用の例です。`excluded/unresolved`は反応と保存判定への参照です。`candidate` は保存則の反証を適用します。`conditioned` は過程と同条件のエネルギーの反証も適用し、参加状態の存在・束縛の反証で枝と供給を除外します。該当する供給は `conditioned.excluded_seeds` に理由を保存します。条件外、量の不足、Mの交換、未同定中間体は理由を辿れます。系内で生成する電子も全反応物の支持に含め、閉路から供給を作りません。

CSVはconservation／energyのverdict・命題・scope・理由・要件・依存・ラベルとtransformationを表示します。PNG／HTMLは保存indexを使います。追加seedは同じ計算への明示再問い合わせであり、その供給・条件・支持案を成果物にも保存します。

探索前に入力粒子へ結び付けた衝突相手は、完全な状態IDを `input.conditions` と `pathways.conditions` に保存します。経路照会では、実際に辿れる枝と、共反応物が未到達の周辺反応を区別します。

`collision_energy_eV` を指定すると、その値と座標系を衝突比較に使います。これを省略した場合、電子・イオン衝突では該当する入射エネルギー欄を実験室系として使えます。入射粒子の種類、標的の静止条件、質量を確認し、採用した入力欄と換算に使った粒子を保存します。指定した条件を束縛・換算できない場合は必要な入力や出典を示します。

`input.conditions.collision_pairs` は、入射粒子・標的の状態ID、`collision_energy_eV`、`collision_energy_frame`、任意の `target_at_rest` のリストです。粒子の並び順にかかわらず同じ入射二粒子の組には一件を指定し、実験室系では入射側と静止標的の役割を保持します。直下の単一衝突エネルギー・役割欄とは併用しません。重心系比較と入射エネルギー依存の係数は、該当する二粒子と座標系を照合します。端点比較の `inputs[].input` は保存リスト上の `conditions.collision_pairs[N].collision_energy_eV` を参照します。係数資料の入射座標系は `validity.unresolved_conditions.energy_frame` で確認します。分布平均は別の量です。

`view --checked` は `conditioned` を起点に、保存則・過程・衝突エネルギーの必要条件が `pass` の枝を対象とする経路照会です。未同定の状態、現行形式の `resolution: lumped` の状態、存在支持・基底アニオンの束縛に反証を持つ状態は、参加する枝と供給を除外します。`structure_unverified` は、明示SMILESの検証結果、または資料内の構造IDに厳密に一致する審査済みの状態支持が得られていないことを表します。同定済みの枝に残る存在支持・束縛の `unknown` は根拠への参照を保持します。PNGとHTMLは実際の支持案と、供給の除外理由 `excluded_seeds` を持ちます。HTMLでは枝の除外理由 `excluded` も確認できます。`excluded` と `unresolved` の状態参照は `{state, assessment, proposition}` で保存判定を指します。チャネルの文献支持と係数の利用可否は、選んだ枝ごとに独立した判定として参照できます。

`pathway` と `network` にCLIで反応の採否条件を渡すと、CSVと同じ条件で選んだ反応集合を使います。経路は選択内の反応に対して `conditioned`、指定時はさらに `--checked` の規則を適用し、共反応物への到達性を求めます。反応表には条件に合うすべての枝が入るため、反証を調べるために選んだ枝や共反応物が揃わない枝も掲載できます。`--via` が選択外の枝を指定した場合と、枝は選択内で共反応物が未到達の場合は別のエラーを返します。選択条件はHTMLのヘッダーと `reaction_selection`、PNGの `reactgen.pathway_query.selection` に残ります。

条件付き経路の代表は各状態の最小AND深さを維持します。同じ深さでは、供給まで辿る各枝のうち最も弱い判定で順位を決めます。`--checked` の条件を満たす支持、保存則・過程・エネルギーが通った支持、未確定の枝を含む支持、参加状態に明示的な反証を含む支持の順です。保存した代表枝と既定表示対象は、保存された到達性との整合を確認して読みます。`view --target STATE --via REACTION_ID` は、指定枝が対象種を正味生成し、全反応物が対象種を除いた供給から到達できるとき、その支持経路を表示します。条件付き照会では、前段に参加状態の反証がない支持を優先し、指定枝を含めて保存則・過程・エネルギーが通る支持があればその範囲を使います。同じ深さでの順位は通常の代表経路と共通です。`network` と `pathway` は同じ照会を使います。

計算入力は同じ反応内の計算や保存された出典を参照します。科学記録参照は原記録ID `record_id` と宣言を識別する `record_ref` を持ち、対象、量、保存された原値・単位と照合します。候補に入らなかった状態から計算に使った記録は、原対象を保持する `related_records`、または元の状態と `calculation_target` を持つ `scientific_records` から辿れます。関連資料の索引は原宣言の対象を使い、現在の候補への採用や資格を与えません。原記録IDが重複する場合も別々の記録を保持します。循環する計算参照は保存検証でエラーになります。

候補外の基底参照で出典を保存した対象と、個別の採用要求を指定した対象は、`metadata.calculation_reference_state_ids` に残ります。`rgen records RESULT --target STATE_ID --quantity QUANTITY` で参照対象の保存記録を確認できます。`target_scope: calculation_reference` は参照状態を表し、探索候補や経路の供給は `states` と `metadata.supply_state_ids` から確認できます。

表示では同じ最小深さの別の生成枝と、その状態が既に存在することに依存し得る後段の生成枝を区別します。経路図の付属情報は照会時の供給 `seeds` と実効供給 `effective_seeds` を保持します。`state_claims` は保存済みの存在・束縛の反証と未確定を、`unconfirmed_states` は同定不足を示します。副生成物を含む参加状態が対象です。探索上限で展開されず個別評価に残った明示式が経路に入る場合、`skipped_requested_expansions` に反応IDごとの探索深さと打切り理由を示します。

状態の`evidence.records`は評価に渡す照合記録、任意の`related_records`は採用していない同組成・電荷の関連資料です。`rgen records`の各記録の`target_match`は、保存した照合groupから導く`exact / compatible / related`という対応範囲で、資料の資格ではありません。完全一致があっても関連資料を消さず、表示で新しく照合・採用しません。

化学式IDで書かれたRegistry記録を明示構造へ照合した場合は、原記録の対象と構造照合の根拠を保持します。状態記録は `molecular_identity`、反応記録は原参加状態IDをキーとする `molecular_identities` にSMILESと出典を持ちます。準位差を明示構造へ適用した場合も、原記録の対象と参照状態IDを保持します。`metadata.input_structure_bindings` は `structures` の割当てを保存し、統合した構造付き供給の元SMILESと正規IDも保持します。再読込み時にRDKitを使える場合はグラフを再照合します。RDKitが使えず表記が異なる場合は、保存時に検証した組合せだけを受理します。

`metadata.verified_state_aliases` がある場合、出力に存在するRegistryの状態名と共通の構造付きIDの対応を示します。根拠は対象状態の `evidence.records` にあり、明示入力の `input_structure_bindings` と区別します。経路・ネットワークの `--seed`・`--target` と資料照会の `--target` は、この対応の状態名も受け付けます。再解析で端点IDが統合された反応には、新しい `reactions.csv` の反応IDを `--via` や反応を対象とする `data_selection.targets` に指定します。

集約状態の `complete_membership_record` は、全構成準位を確認した記録への参照です。構成準位の一部を列挙した `members` とは別です。部分列挙の差は完全定義の競合を意味しません。審査済みの完全定義があればその範囲を使い、資格を持つ完全定義同士が異なれば範囲を未確定にします。他の部分資料・未審査の主張も原記録に残します。`--level-resolution resolved` で置き換えるには、選択済みの個別枝が量論と役割を保って集約枝の範囲全体を覆う必要があります。範囲が未確認または一部だけの場合は、利用できる群枝と選択理由を出力します。群に反証があり有効な個別枝がある場合、両方の選択方法で個別枝を保持します。CSVの `level_resolution_reason`、`level_resolution_coverage` と、対応するDNT・経路の記録から確認できます。共通の粒子配分で役割の対応を確定できない枝は出力に残し、重複の可能性を示します。全構成の根拠が不足する場合は、必要な資料を補って再解析します。

この保存候補の`view`投影は、設定実行の`output.selection.level_resolution`が指定するモデル人口の納品判断とは区別します。モデルで`resolved`を要求した際の群枝は代替として残し、供給や後段が対応しないまま群の納品で成功に置き換えません。[形式12の納品判断](#完全要求と納品の保存形式12)

`rgen records RESULT --target REACTION_ID --quantity delta_e_eV` は、保存済みの状態差と準位差から出典を辿ります。`energy_role: direct` は同じ初終端点の直接差の選択候補で、逆向きに記載された量も含みます。`derived` はD₀・IE・EA・準位差・形成量などの導出に使った記録、`declaration` は計算への使用が記録されていない対象式の宣言です。`energy_uses` は採用値と代替値を区別し、使った対象・量・演算・符号付き係数を示します。反応の `delta_e_eV` を直接選択する場合は `direct` の記録のIDか `record_ref` を使います。

物理対象と定義が適用できる未審査の端点差で、審査が必要な場合は `rgen needs` に `source_review` を保持します。その原記録は `rgen records` で `energy_role: declaration` として辿れます。審査状態を変更して解析し直した後に `record_ref` で指定するときは、新しい結果の参照を使います。明示した有限温度の反応量は原宣言に保持し、0 K端点や断熱電離エネルギー差との比較・採用候補から外します。

外部科学記録の原項は合算前に有限・正・非booleanを確認します。正の分数と同種の重複項は保持でき、負項の相殺は形式不正です。候補の整合判定は同じ規則の違反を`fail`にし、形式不正と科学命題の失敗の入口を区別します。

新規の係数集約・正味差・保存則は、保存された十進係数の加減算を共通に使います。微小な別種の寄与を絶対許容差で消さず、同一種の宣言値だけを相殺します。最終数値はfloat表現の範囲です。

通常のIDは `CF4@ground` や `Ar+@ground` です。多価は `Ar^2+@ground` と書き、`Ar2+@ground` と区別します。通常表現で区別できない相・構造・kind・resolutionには明示suffixを付けます。IDの内部構成を利用者が理解する必要はありませんが、API照合と図のseed/target指定には完全なIDを使います。

## 判定と数値利用

判定は `{verdict, basis, message, proposition, scope, requirements, dependencies, label, blocking_causes}` です。ラベルは保存されたverdict・typed work・依存先から導く投影で、新しい科学判定ではありません。判定は命題と個別の適用範囲を必ず持ちます。verdictは `pass / fail / unknown / not_applicable` の4値です。各命題の適用範囲は個別 `scope` と[現行責務](core_design.md)で定義します。metadataは判定区分全体の説明です。basisは重複しない出典・処理根拠、messageはその命題についての理由です。同一のpassを、別の命題へ流用しません。

表面反応の `consistency` は、壁の指定と宣言過程に対応する気相側の変化を照合します。表面を含む物質・電荷収支を評価するには、表面種や表面の量論が必要です。

気相の一価ground anionで、存在支持と電子束縛を分ける必要がある場合は`electron_binding`を保存します。命題は`ground_anion_electron_binding`です。既存の`state`がこの命題を所有する場合は二重保存せず、そちらを参照します。存在のconfirmedから束縛を推定せず、束縛との不適合が固定終状態の前提に作用した場合はenergy判定から参照できます。独立に計算できるΔやmarginは保持します。状態CSVにこの任意判定の列を表示し、集計の分母は判定を持つ対象だけです。無関係な中性・cationへ欠測を作りません。

電子束縛の判断で比較に使ったEA宣言は、該当する判定の `record_inputs` に対象・量・原記録ID・`record_ref` を保持します。対象アニオンの `records --quantity electron_affinity_eV` は、対応する中性基底の宣言と、使った判定を `assessment_uses` に表示します。

現行の状態 `thermochemistry` は競合していない審査された形成量または有効なNASA表現の有無、反応 `thermochemistry` は比較できるエネルギー関係を表します。状態側のpassは指定温度での利用可能性・利用者の採用要求・存在を保証しません。共通の表示名だけで同じ判定と解釈せず、`proposition` とmessageで確認対象を読み取ります。

| proposition | 確認対象 |
|---|---|
| state_representation_consistency | 候補の組成・整数電荷の表現整合 |
| equation_consistency | 保存則と宣言過程の式patternの整合 |
| participant_state_support | 参加状態の各命題の集約（存在保証とは異なる） |
| channel_evidence_support | 当該対象・過程・scopeのチャネル主張への資料支持 |
| rate_coefficient_availability | 保存DataUseによる指定条件での係数利用可否 |
| state_existence_support | 当該状態の存在を支持する根拠 |
| ground_anion_electron_binding | 対応する基底アニオンの電子束縛 |
| thermochemical_representation_availability | 競合していない審査された熱化学表現の有無 |
| elastic_internal_energy_identity | elasticの左右が同じ物理対象であることと内部エネルギー差ゼロ |
| ionization_threshold_lower_bound | 対応するIEと宣言thresholdの下限関係 |
| penning_energy_requirement | 対応する準位・生成物のPenningエネルギー条件 |
| charge_transfer_energy_defect_consistency | 対応する親・生成物の電荷交換エネルギー欠損の整合 |
| reaction_energy_relation | その他の反応の比較できるエネルギー関係 |

`requirements`は`{responsibility, target, quantity, reason}`の配列です。必要な対象と量・条件、作業の区分と理由を保存します。`user_inputs`だけが実際に受理する条件名を指し、出典の定義・適用条件やモデル未対応を入力項目にしません。数値記録の`conditions.gas_temperature_K`等は同じ受理条件の参照です。`dependencies`は`[state_id, assessment_key]`の配列で、参加状態の集約が参照する保存判定を指します。参照先が存在しない結果は拒否します。参加状態の集約とDataUseからkineticsへの投影は共通規則から導き、保存読込みでも参照先・verdict・重複要件の矛盾を拒否します。kineticsの要件は正規DataUseを参照し、同じ情報を二重管理しません。

状態差が未確定の場合は、対応する断熱IE・EA、実準位差、共通0 K参照の形成量など、適用できる導出が使う対象と量を示します。別の導出による取得方法は理由欄で説明します。値の競合は採用作業、未解像の端点や核種は同定作業です。保存則に明示的な矛盾がある式では、衝突エネルギー判定を対象外として保存します。

適格な端点差の候補が複数あり単一の値を採用できない場合も、`energy` は実行時の採用条件に合う完結した各差を同じ衝突条件で比較します。全候補が必要条件を満たせば `pass`、全候補が外れれば `fail`、結論が分かれれば `unknown` になります。端点差の数値選択で同等と扱う近接値でも、衝突の必要条件が分かれる場合は `unknown` とします。比較結果を返す場合は単一の余裕を空欄とし、比較した余裕と原記録は計算の代替欄に残します。余裕の幅は比較した候補の範囲です。採用条件から外れた値は出典確認のために保持します。

導出に使う一つの量の適格値が競合する場合は、それぞれで導出した差を比較します。複数の量が競合し、対応する計算系列を特定できない場合は出典選択が必要です。競合した導出の手掛かりは、独立した直接値がある場合も残ります。他の経路の欠測だけで、適格な値から決まった判定を保留にしません。必要に応じて量別・対象別に出典を選ぶか、同じ理論水準で計算した反応全体の端点差を比較します。

適格な直接端点差、または量論の相殺後に端点差を決める単一の準位差・電離エネルギー・電子親和力が数値の幅を宣言している場合、`collision_energy_margin_declared_lower_eV` と `collision_energy_margin_declared_upper_eV` に、その範囲から求めた余裕の上下限と原記録を保存します。記録ごとに判定境界をまたぐか確認し、計算欄に理由を残します。`energy` は名目条件についての判定です。

`energy_comparison` は同じ重心系条件で、採用条件に合う異なる完結点値、または単一記録から決まる端点差の宣言幅を比較した場合に保存します。比較範囲で成立が揃えば `pass`、不成立が揃えば `fail`、出典内または出典間で結論が分かれれば `unknown` です。幅の宣言がなく採用範囲の数値が単一に定まる枝には記録されません。幅の両端は同じ科学記録で対応し、図では資料が宣言した範囲を横線で示します。点値の比較は検討した根拠の感度を示します。結合不確かさを求めるには各量の定義と相関を確認する必要があります。CSV、経路、DNTの共通抽出には `--require energy_comparison=pass` などを使えます。 [JCGM 100:2008 §5.2](https://doi.org/10.59161/JCGM100-2008E)

複数の寄与値が変わる端点差は、照合済みの端点計算報告と計算段階が対応する完結値を比較します。元の報告と段階は使用記録の `calculation_report_sha256` と `calculation_stage` で辿れます。組合せを確認できない資料も残る場合、`energy` は `unknown` とし、`energy_comparison` と余裕の代替値には比較できた範囲を残します。この場合、完結した点値が一つでも比較を保存します。両方の判定を採否に使うには `--require energy=pass --require energy_comparison=pass` を指定します。

点値で必要条件が決まり、宣言幅を含めると境界をまたぐ場合、`needs --detail` で `energy_comparison` の根拠を再評価する作業を示します。この作業は `--data-missing` の対象外です。完結した点値間で採否が分かれる場合は、名目判定と根拠比較が同じ出典選択作業を参照します。

入射対を限定すると、その対に照合しない枝の衝突エネルギー判定は適用外です。核種の照合に必要な情報は、保存則と端点差それぞれの結果に残ります。

対応が確定した気相基底状態で、中性から正イオン、または正イオンから上の電荷段に進む端点差は正です。逆向きは同じ差の負符号を使います。同じ基底から励起準位への差も準位の順序を満たす必要があります。直接宣言と導出値に同じ規則を適用します。矛盾する記録は出典確認の対象に残り、他に適格な値があれば計算に使います。

`participant_state_support`は電子以外の参加状態の名前付き判定を参照し、一つでもfailならfail、failがなくunknownがあればunknown、残りはpassです。個々の命題・scopeを保持し、束縛支持を観測存在へ昇格しません。kineticsはDataUseがcoefficientならpass、提供された元量の評価が全てinvalid/out_of_rangeならfail、それ以外はunknownです。命題は提供された証拠集合と入力条件での係数利用で、未取得の全データを含む可用性や反応の不存在を意味しません。DataUseラベルは全範囲外なら`out_of_range`、それ以外の全除外なら`excluded`となり、この同じ規則を使います。

宣言値の整合、モデル内の判定、現象の成立は別です。不確かさ未宣言は測定誤差ゼロではありません。名目点を比較した場合はその範囲をscope/messageへ記録し、区間比較も宣言された範囲の関係として返します。信頼水準・相関・確率分布を推定しません。

電子解離・非電子単分子解離・2粒子会合は、宣言familyに対応する式patternを確認します。対応外の誘起機構は`unknown`です。会合・解離の`consistency=pass`にも、安定化や励起起源を式から決められない旨をmessageへ残します。反応の発生や係数の利用可否は別の判定です。

`data_use`は指定条件で係数を利用する目的の結果です。元の断面積や確率の資格と、係数へ変換するための必要情報を区別し、以下を保持します。

- `status` は `coefficient`、`needs_input`、`needs_transform`、`unavailable`、`conflict`、`not_applicable`。保存則で棄却した式の係数利用は `not_applicable` とし、元の数値記録とその評価は保持します。
- `dataset_id/kind`: 採用した表現。採用不可ならnull。
- `value/unit`: 評価した値と単位。係数以外の確率値はstatusと併せて読む。
- `scope/requirements/reason`: 目的・保証範囲、必要な対象・量・作業、結果の理由。
- `estimated`: 推定によるデータかどうか。
- `datasets`: 元の量ごとのDatasetAssessment。valid、invalid、out_of_range、needs_input、reference_only、unreviewed、unavailable、conflictと個別の意味・不足を保持。
- `disagreements`: 他の適格な記録との数値不一致、または同一IDの内容競合があるdataset ID。採用ID自身は含めない。

同じIDで異なる内容を見つけた場合も、元レコードはevidenceに保持します。単なる利用可否から状態・反応の実在や機構の予測可能性を結論しません。

`datasets[]`は`dataset_id/status/reason/value/unit`に加え、`kind/observable/scope/requirements`を持ちます。kindは係数・断面積・sticking確率、observableは反応衝突・運動量移行等の量の意味です。scalar量は指定条件で評価し、断面積は曲線として確認するため、`valid`でも`value: null`です。単位・収録域、点列または数値表の参照・hashはevidenceへ保持します。外部表の点列を確認する場合は対応するassetも必要です。入力エネルギーから暗黙の一点評価を行いません。ID競合で量を一意に決められない場合はkind/observableもnullになり得ます。

元の曲線の評価へEEDF・分布積分の作業を、元の確率の評価へ入射・流束変換の作業を混ぜません。係数用途のDataUseには、元の記録自身の不足に加えて必要な分布・変換を保存します。直接利用できる係数があれば独立曲線の変換不足で消しません。運動量移行断面積は衝突回数を表す別量へそのまま変換できず、分布積分だけで反応係数が得られるとは扱いません。有効な元曲線と、必要な反応衝突断面積を別に示します。

typed `requirements`が不足の正で、`data_use`と元数値評価へ`required_inputs / required_transforms`や全体方針の`selection`を保存しません。入力できる物理条件は`responsibility: user_inputs`から読み取り、変換名だけで実行済みとは解釈しません。

datasetの`invalid`には、数値形式の不正だけでなく、総過程データと特定生成物チャネルの不適合も含みます。原数値が誤りであることや現象の不存在を一律に意味しません。`reason`で対象と不適合の理由を確認し、元の測定値と条件はevidenceで読めます。

原記録の`status: rejected`は`invalid`、`conflicting`は`conflict`として保持し、`reference_only`でも欠測へ読み替えません。拒否・競合した親反応記録内の数値offerも利用を停止しますが、元の数値宣言を変更せず、別の独立した適格offerは利用できます。除外された記録の修復を、別記録から係数を得るための必須条件にはしません。

evidence内の数値記録は`reaction_target`に正規物理チャネルID、`declared_target`に入口で明示した`reaction/reaction_id/family/type/third_body/surface/stabilization`を必要な範囲で保持します。候補への参照IDと物理IDを区別し、候補を得た境界で対応付けます。同じ数値科学IDの異対象への割当て、明示対象との不一致は入力不整合です。同対象の再取得や値の競合とは別です。過去の記録では両欄を省略でき、原宣言自由文から後付けしません。

明示SMILESの表記が異なる資料をグラフの同一性で照合した場合、`reactions[].evidence.structure_aliases` に、式を照合した元の状態IDから共通比較IDへの対応を必要なときだけ保存します。元の状態ID、原反応式、データの宣言は保持します。再読込みでは組成・電荷・相・準位の整合を確認し、RDKitを利用できる環境ではグラフも照合します。

読込み時はstatusと具体値・単位・選択dataset・不足の関係も検証します。`coefficient`は具体的な速度係数と採用datasetを必要とし、未解決のtyped workを持ちません。新規結果では元の量のkind/observableとevidence、元の量に不適切な変換作業、typed work、採用値・単位と用途結果を照合します。DataUseは元の記録の不足を落としてはならず、必要な用途変換を追加できます。ゼロ係数やゼロ確率は有効な数値で、nullと区別します。

`A=0`のArrhenius係数や明示ゼロ定数はゼロとして利用できます。一方、正の計算値が浮動小数点の表現範囲を超える場合は、元の量を`unavailable`、作業を`external_models / numerical_evaluation_range`とします。計算限界を科学データの不正、入力・資料の欠測、ゼロの係数へ読み替えません。
明示要求がある結果では、量の`selection_policy`が対象・量に適用した正規入力と一致し、採用IDとkindがevidenceの記録を指し、`prefer`・`only`・固定recordの要求に従うことも検査します。不一致IDは保存されたdataset評価に存在する必要があります。

## 数値の採用要求

`input.data_selection.quantities`は全体方針、`input.data_selection.targets.<正規対象ID>.<量>`は個別上書きです。反応の対象量は `rate_coefficient`、`cross_section`、`sticking_coefficient`、`delta_e_eV`、`delta_h_standard_eV`、`delta_g_standard_eV`、`threshold_eV`、`electronic_barrier_eV`、`zero_point_corrected_barrier_eV` です。状態の対象量は `enthalpy_formation_eV`、`ionization_energy_eV`、`electron_affinity_eV`、`excitation_energy_eV`、`proton_affinity_eV`、`gas_basicity_eV`、`mass_amu`、`polarizability_A3`、`dipole_moment_D`、`collision_radius_A`、`thermochemical_model` です。構造入力は `structure_identity` で選べます。存在根拠の範囲指定は未対応です。各要求は次の項目を持ちます。

| 項目 | 規則 |
|---|---|
| mode | prefer（既定）またはonly |
| use | reviewed（既定）またはchecked_calculation。後者も量・対象・原本・モデルの確認を必要とする |
| methods | measured / evaluated / calculated / estimated / unknown のリスト |
| providers | 記録のprovenance.provider識別子のリスト |
| collections | 記録のprovenance.collection識別子のリスト |
| record | 係数・断面積等ではdatasetのID。物性・NASAでは独立状態記録、`delta_e_eV` では対象式への直接量を持つ反応記録を指定する。原記録IDを共有する資料を区別するには `rgen records` の `record_ref` を使う |

`prefer` は、指定した軸をmethods→providers→collectionsの順で比較し、各リスト内の順を優先します。リスト外はその軸の共通の後順位です。`only` は指定したすべての軸を満たす記録に制限し、リスト順を順位として使いません。`only` には少なくとも一つの軸またはrecordが必要です。`quantities`のrecord指定は分析全体の同量へ作用し、指定IDを持たない対象では選択不足になります。`targets`のrecord指定は指定対象の同量だけへ作用し、その対象・量の全体方針を置き換えます。個別記録の固定には対象別指定を使います。適格性検査は免除しません。識別子は明示値を使い、出典台帳への登録を要求しません。

既知providerの別表記は選択時に共通化します（ATcT/atct、NASA_JPL/jpl、PubChem/pubchem等）。NISTは明示SRD69ならWebBook、SRD78ならASDへ対応し、機関名だけからDBを推測しません。未知識別子とrecordは完全一致です。原出典・原宣言・記録IDは変更しません。物理対象の同定とは別の規則です。この指定は読み込み済みの記録へ作用し、未取得の資料や未実行の計算を追加する要求ではありません。

端点差の直接量への `prefer` は、優先軸のいずれかに適格な記録が一致した場合に直接量を優先します。空の優先指定や全軸で該当記録がない場合は、直接量と独立した導出値の比較を続けます。候補外の基底参照には、電荷・準位を介した計算で使う形成エンタルピー・電離エネルギー・電子親和力を `targets` で個別指定できます。実験室系から重心系への換算に必要な質量は、適格な記録の選び直し、提供済み記録の審査、未取得の質量を区別して報告します。

全記録の元の量を評価してから要求を適用します。preferの順位比較は同じkind・observable、係数では同じ速度次数の代替記録内で行います。別の量・速度則を高順位資料へ置き換えません。優先記録が不正・範囲外なら他の適格な記録へ進めます。優先記録の適用条件が不足している場合は、その不足を残します。同じ量の同順位記録が不一致なら`conflict`で、明示優先から一つを採用できた場合も`disagreements`を保持します。出典の優先は数値資格、同定、適用条件とは別です。[保存結果の整合](#保存結果の整合)

異なる次数・物理量のデータは同じ数値でも同等としません。複数の速度則や数値量が適用できるときは、必要条件または固定record・制限による明示選択で用途を定めます。preferの品質順だけで異なる定義を一つにしません。速度則の採用宣言、出典の適用条件の確認、利用者による物理条件の指定は、必要な担当作業を分けて示します。非重複の適用域は競合とせず、条件入力による絞り込みを要求します。競合の場合もtyped workを保持します。

標準ΔH/ΔGをNASAから導出する経路も、構成元の原記録のprovider・collectionで採用要求を評価します。`only` は全構成元、`prefer` は最下位構成元の順位を使い、演算自体のmethodはcalculatedです。直接0 K反応量の `only`・固定recordは直接記録への限定を保持します。

## 熱化学値と出典

`reactions[].thermochemical_calculations`には、選択した命題が使う衝突・準位計算と、要求した形成量参照のΔH・指定温度の標準ΔHとΔG・数密度形K等を投影します。要求の正規結果は`quantity_results`です。評価した量には`status`・`reason`・`requirements`を持たせますが、未要求のΔH・ΔG・Kを一律に作りません。`thermochemistry`判定を選ぶだけでこれらの量が揃うとは扱わず、エネルギー命題の`verdict`と分けて読みます。

保存則で反証された式のΔH・標準ΔG・数密度形Kは `not_applicable` になります。核種収支が未確定の式では、これらの反応量を `unavailable` とし、保存則が示す核種の同定作業を参照します。原資料はどちらの場合も証拠として残します。反証された式の反応量と係数利用は適用対象の集計から外します。

| quantity | 値の意味・条件 |
|---|---|
| delta_h_eV | 共通参照での形成量の生成物−反応物差。参照温度を `delta_h_reference_temperature_K`、共通の宣言圧がある場合は `delta_h_standard_pressure_Pa` に保存 |
| delta_h_standard_eV | 指定温度での標準反応エンタルピー。条件は `delta_h_standard_temperature_K` と `delta_h_standard_reference_pressure_Pa`。適格な熱関数または同じ反応枝・向き・参照点の審査済み反応量を使う |
| delta_g_eV | 標準Gibbs反応エネルギー。適格なNASA7、同じ反応枝・向き・参照点の審査済み反応量、または同一表現の恒等差を使う。使用した `temperature_K` と `standard_pressure_Pa` を保存 |
| equilibrium_constant_number_density | 採用した標準Gibbs反応エネルギーまたは同一表現の恒等差から導く数密度形平衡比。使用した `temperature_K`、`standard_pressure_Pa` と密度次数 `equilibrium_constant_density_power` を保存 |

`standard_pressure_Pa` は熱関数・標準化に用いる参照圧です。装置の運転圧は個別の速度モデルや適用条件が使う量です。現行の入力に運転圧の共通条件欄はありません。[条件と参照の設計原則](core_design.md#条件と参照の適用)

NASA7は指定温度で適用できる資料を反応全体で共通の標準圧ごとに比較します。範囲外、または共通参照を構成できない資料は点評価の競合に含めません。同一参照で寄与が異なる場合や、複数の共通参照が残る場合は選択を求めます。

標準反応量の `record` を明示選択すると、標準圧を入力で指定していない場合はその記録が宣言する標準圧を使います。温度や明示した標準圧との照合は引き続き行います。

| status | 意味 |
|---|---|
| computed | 有限値と使用条件を返す。未解決のrequirementsはない |
| needs_input | 現行計算に必要な利用者条件が未入力。値はnull |
| unavailable | 資格・対象・参照条件の不足や競合、未対応モデル、数値表現限界。値はnull |
| out_of_range | 指定温度が保存モデルの適用範囲外。条件・理由を保持し、外挿せず値はnull |

unitはΔH/Gが`eV`、Kが`m^(-3Δν)`の具体表記（Δν=1で`m-3`、−1で`m3`、0で`dimensionless`）です。Kを逆係数として使う機能や、反応方向・発生を保証しません。不足はその計算のrequirementsへ置き、エネルギー命題へ足しません。例えば温度未入力や範囲外でも参照ΔHを保持し、形成参照不足でも独立NASA値を保持します。電子衝突チャネルの標準ΔG・Kは現行の熱平衡モデルの範囲外として、`unavailable` と理由を保持します。その欄から候補経路の調査に不要なデータ補完作業を生成しません。気相のみから表面反応全体の熱化学を得る計算は未対応です。

Kは`log K = −ΔG°/(kBT) + Δν log(p°/(kBT))`の項をまとめてから指数化します。最終値が有限でも中間項だけがoverflow/underflowすることを避けます。最終値そのものの表現限界は計算不能として保持します。

各計算は値・条件・不足を自身の構造化結果へ保持します。表のΔH・ΔG・Kはその計算結果から表示します。`assessments.thermochemistry` は宣言値と端点の整合を評価する命題で、各計算値の利用可否とは別です。ΔH・ΔG・閾値のエネルギー単位は反応イベントあたりのeVです。

`delta_h_eV`の参照不足・不一致や上限・近似注記では点値ΔHを返さず、その計算の理由・必要作業へ残します。`temperature_K`はNASAの標準G/K計算に使った温度で、ΔH参照温度とは別です。同一状態が両側で打ち消される場合、その状態の量・参照を要求しません。相・構造・状態が異なる項は打ち消さず、式の参加者や速度則から粒子を削除しません。電子・表面を含まず、全参加状態が明示された気相基底状態で完全に打ち消される場合は、温度・係数・標準圧に依存せずΔG=0・K=1をcomputedとして返します。未使用T/pをconditionsへ置かず、Kには密度次数0だけを保存します。未知相・非気相・非groundはこの恒等枝へ入れず、存在や別命題の不足も解消しません。`delta_g_eV`は標準状態モデルの量で、混合組成や非平衡の反応方向を返した値ではありません。

`Property.formation_reference`は`temperature_K`（0以上）、`basis: standard_elements`、`standard_pressure_Pa`（正値）、任意の`electron_convention: ion|electron`、`electron_enthalpy_eV`（非負）を保持します。欠落欄は不明として保存できます。反応熱は正味寄与する種の共通温度・元素基準・標準圧を使います。0 Kの気相種だけで共通の元素基準を持つ場合は、全記録で標準圧が未宣言の組も使えます。0 Kでは両電子規約が一致します。有限温度のイオンは規約を揃え、ion規約で自由電子の化学量論が変わる場合は電子形成量を明示します。

形成量による反応熱は、正味量論に寄与する全粒子に共通する参照条件ごとに比較します。他の温度や基準の記録は個別に保持します。結果を一つに確定できない場合は `delta_h_eV.alternatives` に条件・値・入力記録が入ります。`rgen records RESULT --target STATE_ID --quantity enthalpy_formation_eV` から各参加状態の記録を確認し、`data_selection.targets` で共通参照の記録を選べます。 [形成エンタルピーの参照](registry_data_guide.md#形成エンタルピーの参照)

evidenceには宣言値、tier、status、出典、存在根拠、membership、thermoの相・標準圧力、datasetの次数・単位・不確かさ・asset情報を残します。`provenance` は明示されたprovider、collection、release、record_id、citation、URL等です。`source_declaration` は原宣言、`method` は科学的方法、`review_scope` は宣言された審査範囲を保全します。provider名から方法や品質を推定しません。これらの保存だけで各宣言を承認しません。実測SHA-256と宣言SHA-256は別々に保存します。読込みで保持可能なdataset等の非有限宣言はevidence内で文字列として保持し、計算に採用した数値は有限値だけにします。

取得側の要求query・対象別名は`source_declaration.acquisition.request`に保存します。同じ物理対象・原記録の取得検索文脈だけの差を科学的な内容差にしません。独立に返された`source_identity`や未知の科学条件・注記は保持して比較します。反応snapshotから作る参加状態表現は反応原IDを状態原IDへ流用せず、原反応への派生参照を保持します。

明示scopeは存在宣言の `state_existence`、個別Propertyの物性名、NASAの `thermochemical_model`、反応記録の `channel_assertion`、`threshold_eV`、`delta_e_eV` をそれぞれ制限します。scope外と `status: rejected/conflicting` の宣言は、資格あるtierでも計算に採用しません。Property・NASAのstatusもevidenceへ保存します。Propertyの `qualifier` は非束縛等の科学的内容として区別します。科学記録のscopeが空または省略されている場合は、どの命題・量にも審査済みの資格を与えません。使う主張に対応するscopeを各記録へ明示します。

scopeは承認する命題、statusは科学宣言自体の受理・拒否状態です。親状態記録の拒否・競合はその宣言全体の利用停止で、個別Property・NASAの審査から復活させません。部分的に否定・未確定の存在主張と適格な物性を別資格で扱う場合は独立記録へ分けます。宣言の拒否を現象の不存在とは解釈しません。

同じ反応IDに複数の科学記録を保持し、channelと各energy Propertyの資格・競合を主張ごとに評価します。競合・不正な量は除外し、当該量を使うエネルギー命題だけを未確定にします。別量だけの不一致をチャネル根拠や独立計算へ広げません。エネルギー関係の除外量はそのmessageへ、Hf/NASAの計算不能理由は独立calculationへ残します。入力overlayの`reaction_records`とRegistry channelの`records`は、正規結果では共通の`reactions[].evidence.records`に保存します。純粋な主張のrecordは`datasets: []`で、数値を併記したsnapshotの数値は独立経路からevidenceへ届きます。反応の量の定義・独立出典・不確かさは共通Propertyで保持します。Property/NASAも量別・対象別要求を適用します。新モデルの参照条件は用途に応じて拡張します。

同一対象の存在根拠が相反した場合は、照合のexactを保ち、存在判定をunknownとして根拠の相反を示します。独立物性・NASAは自身の資格で評価します。assetの実測SHA-256は保存時の観測を保持し、再分析では実際に使うbytesを照合します。保存結果の読込みは再分析せず、保存された判定をそのまま扱います。

励起値の数値資格はevidence内の `properties.excitation_energy_eV` の値・単位・tier・sourceで表します。状態記録は励起エネルギーをこのPropertyだけに保持します。別レコード間の値の競合は保持して評価します。存在のstatus更新でこのPropertyを昇格させません。正規化された絶対不確かさは親の値と同じ単位で表します。

科学記録の正規IDと出典の原 `record_id` は別です。新しい状態snapshotの原IDはprovider・collection・release・source_idの名前空間から `source-state`、原IDがない宣言は `local-state` IDにします。正規状態記録の `id` は対象、`record_id` は科学宣言を識別します。入力するoverlay・Registryの科学記録IDと、受理した正規結果内のIDは再生成しません。

反応の科学記録は原IDから `source-reaction`、原IDなしで `local-reaction`、明示snapshot `id` から `reaction-record` IDを作り、正規結果の候補反応IDと区別します。数値記録は明示した正規 `id` を保持し、省略時は同じ原ID名前空間と科学内容に基づくIDを生成します。明示scopeの数値資格はその `kind` に限り、他の主張の審査を数値承認へ流用しません。

標準acquisitionの日時・原本保存先、同じ検証済みasset bytesの保存場所だけが異なる再取得は科学的競合とせず、各原宣言を残します。検証できないbytesは同一と推測せず、未知の物理条件・注記、値、方法、資格の差は比較へ残します。evidenceの科学IDは、この併記や競合保存によって複数回現れる場合があります。候補状態・反応のID重複とは区別します。

同IDの定数・Arrhenius数値記録では、振幅・Ea・同じ物理量の適用範囲・絶対不確かさの明示単位が等価なら、単位表記の違いだけを競合にしません。同単位の異値は厳密に区別し、異単位換算にはroundoffだけを許します。observable・速度次数・scope・資格・出典と未知の科学欄の差は保持します。数値評価、ingest/adopt、保存選択の整合検証は同じ比較を使いますが、原宣言やfingerprintの内容表現は変更しません。数値表・未知modelをこの変換で等価と推定しません。

### 量の定義と独立した反応エネルギー

`Property.definition`は明示された量の定義です。IE/EAは`atomic`、`adiabatic`、`vertical`を区別し、groundのエネルギー評価は適合する定義と物理対象だけを使います。定義不明の分子値、垂直値、未対応の相・対象はその比較へ適用しません。単位がeVでも別測定量を同一視しません。

`excitation_energy_eV` は対応する物質基底からの準位差です。`level_energy_above_ground`、分子電子状態の `adiabatic_0k_term_gap`、分子振動の `harmonic_fundamental`、分子回転の `rigid_rotor_at_equilibrium_geometry` を対応する準位に使います。既存の定義省略記録も対象・参照・審査が合えば使います。垂直励起など別の定義を持つ記録は原宣言に保持します。明示の非0 K参照は衝突端点差・専用Penning比較・0 K生成量への準位補正に適用しません。比較可能な実測値と計算値には、同じ出典選択を適用します。

反応科学記録およびRegistry channelの`energy_properties`は`threshold_eV`と`delta_e_eV`をキーにしたProperty mappingです。Propertyは`value/unit`、`definition`、独立の`tier/status/review_scope`、`method/provenance/source_declaration`、任意の`uncertainty`を持ちます。閾値の定義は`channel_threshold`と`appearance_energy`、差は`products_minus_reactants`を区別します。appearance energyを衝突閾値へ流用せず、未対応qualifierから数値限界を推測しません。これらの定義だけでは測定の時間窓・エネルギーframe等を保証しません。

外部形式の入力adapterは、取得元の定義に従って量を`energy_properties`へ変換し、出典・資格・原宣言を保持します。量の定義、測定誤差、Propertyの資格は個別の記録から判断します。

## 補助表・図

`states.csv` と `reactions.csv` は一覧です。`judgments/KEY.csv` は反応の一つの判定、`judgments/state-KEY.csv` は状態の一つの判定を表示します。状態の `state` 判定は `state-support.csv` です。表は `id` で正規結果や出典へ対応します。同じ表示名の状態はIDを添えて区別し、反応の安定化は独立列で示します。判定を持つ対象ごとに `verdict`、`label`、`proposition`、`reason`、`scope`、`basis`、`blocking_causes`、`next_steps`、`depends_on` を表示します。

反応に対応した標準反応量・経路障壁があるときは、`reaction_quantities.csv` を出力します。各行は枝の過程・安定化まで一致する `evidence.observable_records` の原記録を示します。過程が未割当の資料や別過程・別安定化の宣言は `related_records` に保持し、`rgen records --quantity` で関連資料として確認できます。`delta_h_standard_eV` と `delta_g_standard_eV` は温度・標準圧付きの値です。同じ枝・向き・温度・標準圧で審査済みの記録は、通常解析の標準熱化学量に使用できます。競合や参照の選択は計算結果に残します。`conditions.thermochemistry_standard_pressure_Pa` は熱化学の参照圧を選びます。`electronic_barrier_eV` と `zero_point_corrected_barrier_eV` は指定した経路と向きの分離反応物基準の参考量です。表には定義、基準条件、審査状態、出典参照が付きます。同じ量の別資料・条件・経路は別行です。ネットワークの反応詳細でも確認できます。

| 判定表 | 固有の列と読み方 |
|---|---|
| `energy.csv` | `projectile_state` と `target_state` は適用した入射条件の状態ID。役割が未確定の場合は `collision_entrance` に入射側の状態IDを表示。入射値・座標系、重心系の値、端点状態差、余裕はそれぞれ独立列。元の入力欄は `collision_input` で辿れる |
| `reaction_evidence.csv` | 生成物付きチャネルの命題・結論・根拠。閾値の原宣言と定義・条件は出典レコードで確認 |
| `thermochemistry.csv` | 反応エンタルピー差・基準温度・標準圧力、ギブズエネルギー差 |
| `kinetics.csv` | 係数用途、元の量・値・単位・記録ID、係数利用に必要な作業 |

`collision_energy_margin_eV.inputs` の `input` を持つ項が照合済みの宣言を指し、状態ID・入射値・座標系・標的静止の既知項目を保持します。`conditions.relative_collision_energy_eV` は重心系の値が決まった場合に保存します。照合済みの入射条件があっても、余裕を算出できなければ余裕欄は空です。保存則・適用相などの前提で比較対象から除外した枝には適用条件を付けません。エネルギーの `pass` は、保存された命題の必要条件が成立したことを示します。文献閾値、装置条件での発生、確率やレートは個別の根拠を確認します。

`rgen view RESULT --kind csv` は正規結果から一覧と判定表を再生成します。`--judgment KEY` は指定した判定表を再生成し、`--verdict` でその判定だけを絞れます。`--family` は保存済みの衝突区分、`--process` は宣言された過程または保存された重粒子準位移行の分類、繰り返し指定できる `--require KEY=VERDICT` は保存済み判定に一致する枝を選びます。`--require-computed QUANTITY` は正規結果の `thermochemical_calculations[QUANTITY].status` が `computed` の反応を選びます。例えば `delta_g_eV` の抽出は `thermochemistry` 判定の結論と独立です。採否条件はすべての論理積です。反応フィルター付きの照会は反応だけを対象とします。絞った表は既定の `selection/` に `*.filtered.csv` として保存します。該当行がなければヘッダーを残します。`--out DIR` で出力先を変更できます。

集約準位の枝と構成準位の枝が絞り込み後の集合に共存するとき、`--level-resolution group` で群を、`--level-resolution resolved` で構成準位を選べます。保存された構成員、量論、過程、反応上の役割と安定化の対応を共有の選択処理で確認します。選択は既知の重複に作用し、成分の列挙が完備しているかは資料から確認します。同じ指定を反応表・図・経路・DNT・不足一覧で使えます。

`rgen needs RESULT`は概要、対象・量・責務による既知の必要情報`work`、保存判定・データ除外の指摘群`needs`を返します。`summary.known_prerequisites`は異なる対象・量・作業の組合せ数、`derived_findings`は既存結果から派生した指摘数、`findings_without_prerequisites`は具体的要件を記録していない指摘数です。判定が対となる端点を特定した場合、`related_state` も作業の区別に使います。`work.target_tasks`は各分類内の必要情報数で、同じ原因・一括解消を保証しません。`--detail`の`details`は全対象・理由、`work_details`は必要情報ごとの理由・影響判定を持ちます。状態参照やDataUseの同じ不足を作業として重複計数しません。失敗した命題、範囲外データ、資料不足、同定、未対応モデルを区別し、`fail`を無条件の修復・削除要求にしません。

設定実行の結果では、`delivery.completion`とその理由である`delivery.selection_pending`を常に表示します。未生成の採用指定対象も対象・理由を保持し、科学量の欠測や追加取得作業へ読み替えません。`--detail`の`delivery.pending`はcoverageで保留された反応です。`--data-missing`や反応の絞り込みを使っても、この納品判断は保存された全体の結果を示します。

work_detailsは保存済みの不足・責務・依存先を表示します。`Requirement.data_request`の科学参照を含む完全要求を保持し、作業の重複判定にも使います。実行資源やジョブ入力をneedsへ保存せず、計算対象を推定する専用テンプレートも持ちません。計算準備は同じDataRequestと明示物理入力を使います。[計算準備](computation_design.md#共通要求から端点ジョブを準備する)

`needs` に `--family`、`--process`、`--require`、`--require-computed` を渡すと、反応抽出と同じ規則で選んだ枝と、その参加状態の不足を表示します。対象数は `selection_scope` に示します。適用外の計算・係数用途は指摘集計から外し、原数値資料に個別の指摘がある場合は表示します。係数用途に必要作業が記録されている場合は、その担当区分を表示します。作業がなく、係数用途が `out_of_range` または `excluded` と保存されている場合は `excluded_data` にまとめます。

`needs --target STATE_ID` は保存された条件付き経路で、指定状態までの最小段数を満たす全ての支持枝を対象にします。先に全反応から支持枝をたどり、その集合に `--require` などの絞り込みを適用します。これにより成立済みの前段を経る保留枝も抽出できます。`selection_scope.target_pathway` に対象状態、条件付き到達性、絞り込み前の支持枝数を示します。後段の帰還枝や未到達の生成案も調べる場合は、経路図の関連枝を参照してください。

`rgen view` は図を既定の `graphs/` に生成します。`energy` は照合済みの入射対ごとの符号付き重心系余裕を描きます。複数の推定値を比較した枝は一つの反応式の行に各点を描きます。点を描いた枝数と照合した枝数を示し、余裕を算出できなかった枝は表で確認できます。同じ対が複数ページになる場合は共通の数値軸を使います。`judgment --judgment KEY` は反応の一つの判定について、衝突区分ごとの件数と割合を描きます。未確定・適用外・判定未記録を区別します。エネルギー図・判定図には反応の絞り込みを適用できます。

`reaction --reaction ID` は一反応の量論と参加状態を示すSVGです。`pathway --target STATE` は対象種への代表経路のPNGです。反応ノードに過程と照合済みの入射エネルギーを添え、各反応の両側と量論を直接描きます。同じ反応段の局所的な電子ノードは、入口と出口それぞれで共有します。各反応の矢印と量論は個別に保持します。中間種への接続は、上流で生成された電子を含め、保存された支持関係を表します。第三体Mは両側、表面の宣言は反応ノードに添えます。既定出力先では照会ごとに別名を使います。`reactgen.pathway_query` の `blocked_direct_producers` は保存判定による除外と、未到達の共反応物を区別します。

`network` はオフラインHTMLの詳細閲覧です。過程・適用した入射条件・選択した判定を絞り、保存則と過程の `pass` を追加条件にできます。`--target` を指定すると経路を開きます。`matrix` は反応列と状態行の参加関係を表示し、8000列以下で `matrix.png`、超過時は索引とページごとのPNGを生成します。図は対象となる保存結果の探索範囲を示します。再解析後に使う図は新しい結果から生成します。

`rgen records RESULT --target ID [--quantity QUANTITY]` は出典と選択に使える記録IDを表示します。数値記録の `native_evaluation` は元の量の保存評価、反応単位の `coefficient_use` は係数用途の結論です。`coefficient_use.dataset_id` は保存された選択先で、係数が未確定のときも候補を指す場合があります。`--quantity` は記録一覧に作用します。反応単位の係数評価は異なる量の記録を指すことがあります。`--detail` は保存されている適用条件・選択・不一致・不足の詳細を含めます。保存されていない評価や未実行の判定は補いません。

計算記録の詳細にある `calculation_assets` は解析時に照合したローカルの原本とハッシュです。`calculation_asset_error` は原本を検証できなかった理由を示します。保存済み結果は解析時点の記録を保持します。Registryやoverlayの配置先を変更した場合は、再解析した結果から新しい配置を参照できます。

### DNT向けの出力

`rgen view RESULT --kind dnt [--out DIR]` は既定の `dnt/` に DNT+／DNT+DM の前処理用データを保存します。入口が量論係数1の気相イオン・中性粒子各一者で、保存と過程の判定が `pass` の二体反応が対象です。第三体・表面・外部安定化を指定する枝と、入口・出口の参加状態に存在や基底アニオンの電子束縛の反証がある枝を除きます。エネルギーや文献支持の反証、状態支持の未確定は理由を付けて残ります。経路の到達性も抽出条件に含めないため、件数は前処理の候補数を表します。

`--family`、`--process`、`--require`、`--require-computed`、`--level-resolution` は反応CSVと同じ規則で枝を選び、DNT向けの対象条件と両方を満たす枝を出力します。絞り込んだファイルの既定の保存先は `selection/dnt/` で、採否条件はYAMLの `analysis.reaction_selection` に入ります。

| ファイル | 確認できること |
|---|---|
| `dnt_pairs.csv` | 粒子対ごとの候補件数、換算質量、物性値と宣言状況、双極子によるモデル候補。衝突半径の `record_tiers` は収録宣言の区分で、例えば `estimated` が含まれる。 |
| `dnt_channels.csv` | チャネルごとの反応式・過程・各判定と理由。端点差・文献閾値・重心系衝突エネルギー・衝突余裕を表示。複数の余裕を比較した場合は `compared_collision_margins_eV`、集約と成分の重複が確認できる場合は `overlapping_reaction_ids` を表示。 |
| `dnt_inputs.yaml` | 粒子対の物性宣言、反応候補と数値の根拠、照合済み条件を保持する機械向け出力。 |

CSVはBOM付きUTF-8です。両表を `projectile_state` と `target_state` で対応づけ、`reaction_id` から正規結果の根拠へ辿れます。未確定の数値は空欄になり、ゼロは数値で表示します。該当する入口がない場合、CSVは見出しのみ、YAMLは `pairs: []` になります。

| 欄 | 内容 |
|---|---|
| `analysis`、`states` | `analysis` は元の形式、証拠指紋、探索の完了、物理条件。`states` は入口・出口IDに対応する組成・電荷・相・構造・状態・確認できた構成準位。 |
| `pairs` | 状態の `collision_properties` を参照します。対象と量を照合した点値は `qualified`、競合は `conflict`、適格な値が保存されていない場合は `unavailable`。原宣言は別に参照できます。適格性を表示側で新たに判定しません。 |
| `reduced_mass_amu`、`neutral_dipole_model_hint` | 両質量の宣言値から換算質量 $\mu=m_\mathrm{ion}m_\mathrm{neutral}/(m_\mathrm{ion}+m_\mathrm{neutral})$ を計算する。永久双極子の点値がゼロなら `dnt_plus`、正なら `dnt_plus_dm`、値が決まらなければ `null`。中性分子の双極子によるモデル候補を示す。 |
| `channels`、`energy_records` | `channels` は保存判定、文献閾値、`endpoint_difference` と `collision_energy_margin` の点値・代替値・条件・計算入力を保持する。集約準位の端点差は保存済みの上下限を保持する。各計算入力の `record_ref` は `energy_records` にある元記録に対応する。 |
| `overlapping_reaction_ids`、`unverified_overlap_reaction_ids` | 量論と粒子の役割まで照合できた重複と、対応が未確認の重複候補。該当する枝で出力する。 |

出力形式は `reactgen_dnt_preprocessing`、`schema_version: 3` です。比較値・元記録・集約と成分の重複情報を保持します。外部の実装に渡すときは、入射・出口の状態範囲、選んだ粒度、相互作用パラメータ、エネルギー格子、ソルバー形式を確認します。

## 保存結果の整合

正規YAMLの公開は単一replaceです。複数のCSVを同時にatomic公開する保証はありません。CSV失敗時は `PartialOutputError` とCLI終了コード1で「正規結果は保存済み、CSV未完了」を示します。正規結果単独の読込みは可能です。API `export.read(..., verify_views=True)` はCSVの欠損・hash不一致を検出し、`rgen view RESULT --kind csv --out DIR` で再生成できます。

`helper_views`の宣言hash自体も、正規内容から導いたCSVと一致する必要があります。判定・値・理由等を手編集して古いhashを残した結果は、CSV確認を省略した読込みでも拒否します。正規結果の変更は再分析で行い、補助CSVだけが古い場合は再生成します。全YAML入口は同一mapping内の明示した重複キーを拒否します。

schemaは型・必要フィールド・語彙を確認し、`result_validation`は有限値、重複ID、物理同定、反応・原記録・完全要求の参照、入力と供給、数値利用・命題・条件・採用方針、集計・完了の整合を検証します。未計算の量へ数値を置く結果や、成功値へ未解決作業を残す結果は拒否します。読込みは外部取得や科学計算エンジンを起動しません。checked_calculationは保存報告から再構成し、形式の受理を科学的な審査へ昇格させません。

数値量の利用可能な評価は、原datasetの停止・審査範囲・宣言表現・適用条件と照合します。点利用する出典の座標系・入射粒子・標的と反応の整合も共通規則で確認し、原表や換算用の状態量を必要とする数値再計算とは分けます。停止した親だけが供給する資料を採用せず、独立した適格な供給は保持します。元の表を開き直したり、保存済みの不正・未利用の評価を宣言だけから成功へ変更したりしません。

正規結果では、Caseの同じ適用点・定義の`quantity_results`と反応行・状態物性の投影を照合します。別条件や別参照の要求を基準点の値へ合わせず、保存した原記録・数値評価・演算入力に基づいて値、単位、採用方針の整合を確認します。`delivery.reaction_ids`はcoverageの納品済み集合と一致し、除外理由と完了は同じ保存要因から導かれる必要があります。未生成の採用指定対象も`selection_pending`へ保存します。この検査は資料の再取得・科学的な再審査・採否の再実行をしません。

## ラベルと不足率

| label | 意味 |
|---|---|
| satisfied / not_satisfied | 保存された命題の成立 / 不成立。反応全体の採否ではない |
| data_missing | 必要な科学量・宣言・出典条件の不足 |
| input_missing | 利用者が供給できる物理条件の不足 |
| review_required / identity_unresolved / selection_required | 資料審査 / 物理対象の同定 / 記録選択が必要 |
| model_unsupported / interface_unsupported | 計算・変換モデル / 必要入力の入口が未対応 |
| unresolved | 原因が複合する、または保存情報から一原因へ限定できない |
| available / computed | 当該数値用途で利用可能 / 当該量の計算成功 |
| excluded / out_of_range / conflicting_data | 数値記録の除外 / 範囲外 / 科学宣言の競合 |
| not_applicable | 命題の対象外 |

`blocking_causes`は未確定に作用する原因です。複合原因では`label: unresolved`と複数原因を保存します。
成立・不成立・数値除外へ不足ラベルを重ねません。kineticsはDataUse、参加状態はdependenciesの保存結果へ
従います。Curve availableから係数成功、係数利用不可から反応不存在は導きません。

`summary.coverage.judgments.<states/reactions>.<domain>`は`total`、対象外を除く`applicable`、
`by_label`、`data_missing`、`data_missing_fraction`、`unresolved_by_cause`、命題別`by_proposition`を持ちます。
割合はdata_missing/applicable、分母ゼロならnullです。`coefficient_use`と`thermochemical_calculations.<量>`も
別に集計します。`native_quantities`はkind/observable別の元記録の評価件数で、係数用途と分けます。
同じ記録を複数チャネルで評価した場合は評価ごとの件数で、独立観測数にはしません。
`targets.<states/reactions>`は候補総数`total`と、少なくとも一判定にデータ不足がある候補の
重複しない件数`with_data_missing_judgment`です。
原因件数は重なり得ます。候補・所見・作業の件数を混ぜず、機構完成度や反応発生率とは解釈しません。

`rgen needs RESULT --data-missing --detail`は保存`blocking_causes`に`data_missing`を含む未確定結果を抽出します。
複合原因で`label: unresolved`の結果も対象です。
`data_completion`はsource情報・調査の補完作業、`coverage`は保存された全体の不足統計です。

`rgen records RESULT --target ID [--quantity 量] [--detail]`は選択可能記録の内容を表示します。
通常表示は値・条件・資格・出所、詳細表示は全原宣言です。`targets`の方針はその対象だけで全体方針を上書きします。
NASA計算の選択は指定温度の範囲内で行い、状態の表現有無は温度利用を判定しません。

## 設定実行と必要量の照会

`rgen run --config config.yaml [--out NEW_DIRECTORY]`。Caseの科学入力と、何を揃えるか、どの取得・計算を使うかを分けます。[通常利用](../README.md#configyaml-から実行する)

| 項目 | 責務 |
|---|---|
| case | Case mappingまたはYAMLパス。粒子・条件・判定・探索範囲・採用方針 |
| evidence | 読み込むRegistry/snapshot/overlayのリスト。並びは採用順位ではない |
| requirements | states/reactionsの量リストと、targetsの対象別要求。省略不可、{}は候補のみ |
| providers | id/operation/source/inputs/resources/when/enabledのリスト。並びが補完順 |
| persist | 新規記録の保存先。存在すれば次回以降も参照し、無ければ作成 |
| output | directory/selection/views |

requirements.targetsは `{名前: {target, quantity, definition?, related_state?, reference?}}`。targetは正規状態/反応IDまたはcase.reactionsに一意に対応する式です。量aliasは共通境界で正規化します。適用条件はCaseに一度だけ置き、各量が消費する条件を束縛します。referenceは科学参照で、temperature_K/basis/standard_pressure_Pa/electron_convention/electron_enthalpy_eVを使います。明示した参照軸をCaseの運転条件で上書きせず、その量が消費できない参照はnot_supportedです。別条件の反応セットを部分要求へ上書きする入口ではありません。

CaseのstructuresはSMILES文字列、または`{from: evidence}`です。ガス・供給と明示反応の参加状態を対象にします。後者は`structure_identity`要求として取得順へ接続し、解決すれば同じSMILES・状態IDを解析と計算へ渡します。未解決のreferenceは保存入力にも残り、generation gapと量の未確定理由を保持します。解決した構造は`metadata.input_structure_bindings`へstate/smiles/任意のrecord_refsを保存します。原記録参照と保存出典のonly/record制約の矛盾は拒否します。明示生成物は正規化後の参加状態IDを構造mappingのキーにします。

探索上限で候補外となった明示構造入力の原記録もscientific_recordsへ保存し、input_structure_bindingsから参照します。構造入力だけを探索粒子や供給、基底の計算参照へ追加しません。`rgen records RESULT --target STATE_ID --quantity structure_identity`は保存した構造宣言を返します。record指定は、原科学記録を一意に指すrecord-refを優先し、対応がなければ従来のrecord_idを使います。この規則を数値・構造で共用します。

`structure_identity`のavailableは検証できたsource graphをモデル入力に使える意味です。原記録のimported/reviewed、存在・電子状態の帰属・科学的採用を変更しません。providers/methods/collections/recordの選択軸を使えますが、数値用`use`はこの量へ指定しません。曖昧な構造、核種の不一致、原本不整合、グラフ検証の未対応を成功へ変換しません。

明示した状態物性は候補外でも照会でき、供給や経路へその状態を追加しません。量照会は候補外targetを含む正規化済みdata_selectionを適用します。反応の正規結果は反応解析に作用する採用指定を持ち、量出力のdata_selectionは量照会に実適用した指定を保持します。

providersのoperationはacquire、compute.endpoints/electronic/barrier/thermal/levelsです。whenはmissing（既定）/always、enabledはtrue（既定）/false。未知の取得adapterは入力で拒否します。取得能力と科学的な利用可否は別で、capabilities.queryableとraw_onlyを区別します。計算inputsはmodel/states/量固有の物理入力で、requests/quantities/workや対象・温度を重ねたjobは受け付けません。必要量・反応式・温度等は共通要求から既存jobへ投影します。構造・核種・多重度・電子状態・計算法は推測しません。

providerは完全要求から具体操作を準備し、実行できるものだけを設定順に実行します。同一run内では、同じ要求の同じ科学入力を成功・失敗によらず再バッチ化しません。構造や親原本等の実入力が変われば別操作です。準備不足は未実行のままで、入力が揃えば再準備できます。alwaysは既存値にも働きますが、空要求から一括資料を導入しません。一括file sourceは独立acquireでsnapshotを作りevidenceへ移します。Offは操作のみを抑止し、data_selectionは保存記録の採用を決めます。snapshotを得た時だけpersistへ保存します。

採否条件で未知の枝を消す前に必要量を展開します。保存則・式の整合や条件付き到達性で反証・到達不能となる枝は、完成した反応セットへ入れません。必要量を満たす枝を選んだ後、その同じ集合で全反応物の到達性を再確認します。必要なproducerが量不足で除かれた場合、後段だけを供給済み扱いしません。強制providerは採否前の構造的な対象範囲も処理するため、別出典・計算値を優先して再評価できます。

output.selectionはfamily/process/verdicts/level_resolutionです。数値が必要な場合はrequirementsへ一度だけ宣言します。CSV・ネットワーク・DNTは保存したdeliveryの同じ納品集合を使い、needsは納品を保留している対象の不足を保持します。任意判定をOffにしても明示した必要量は評価し、入力不足・未取得・同定・出典選択・審査・モデル未対応はその量の結果に残します。省いた判定を実行済みにしたり、その省略を量のnot_runへ読み替えたりしません。

run.yaml形式3はconfig/物理入力の原本とhash、正規Case、初終evidence fingerprint、具体job、完全要求ごとの成果、永続保存、量評価、採否保留、納品除外、delivery、completionを保持します。providersのjobにはoperation/payload/resources/coverageを保存し、coverageの各項は完全request、output slot、その要求の科学入力IDです。操作statusはcompleted/failed、未実行の不足はpreparationに残します。トップレベルcoverageはprovider・要求IDから実行job/outputへの明示対応です。attemptはrequest全体を持ち、statusはproduced/not_found/not_supported/failed/identity_unresolved/needs_inputです。取得成功と科学的利用可否を分け、必要量・採否・人口表現・探索・保存・強制実行から完了を導きます。反応数だけで個別量照会の完了を変えません。

構造解決後は現在の物理対象へ完全要求を束縛して再準備します。過去の試行を書き換えたり、target/quantityから要求対応を推測したりしません。準備不足は実行履歴へ入れず、現在の要求への明示結果で強制実行を判定します。同じHTTP原応答はrun内で再利用できますが、新しい対象や量への投影は科学的な同定・利用評価へ戻します。

DataAttemptの任意欄identified_targetは、request.targetに対して取得宣言が実際に指した状態IDです。outputは具体操作の出力slotです。producedは取得宣言の存在を表し、その要求への利用可否はquantity評価が決めます。PubChemの構造検証不能と未収録を分け、補助応答の失敗も記録します。各HTTP試行のcode・再試行等はacquisition.http_attemptsへ保存し、応答原本はhash付きで保管・再配置します。

重い計算resourcesはthreads/memory/timeout_sです。timeout_sは各engine jobの有限な実行上限で、省略時86400秒。実効設定と既定/明示の別、終了状態、pid・returncode・所要時間をexecution.json、標準出力・標準エラーを別原本へ保存します。時間切れ・native異常終了は量別failedで、途中snapshotはpartial_snapshotとして保持し通常の採用へ渡しません。workerの入力不正は入力エラー、予期しない実装エラーやprotocol不正はCalculationProcessErrorで区別し、runはfailed・CLIは終了コード2です。既存親を使うthermal/levels/prepareは外部engineを起動しません。

result/result.yamlは全候補・quantity_results・deliveryの正規結果です。selected/reactions.yaml・CSVは同じ納品判断の集合、selected/data.yamlは正規量評価の値・定義・条件・原記録参照の投影です。needs.yamlにはrequired_quantitiesとdelivery.selection_pendingも保存します。新たに取得したraw・manifestと計算原本はhash付きで追跡し、Registryへ保存する際はコピー・参照再配置を行います。取得原本のローカル参照にはpathとhashの両方を必要とし、引用URLや上流manifestの宣言と区別します。

量出力のrecord_refsは、source_resultの正規原記録と、必要に応じたdata.yamlの参照から辿ります。候補外や未確定な量の引用記録も正規結果へ残し、元の科学記録の形式・資格・出典を保持します。候補外のchecked_calculationにも必要な計算報告原文をcalculation_reportsへ保存し、同じ報告を投影ごとに別の科学記録へ複製しません。

QuantitySelection.useはreviewed（既定）/checked_calculation。後者は既存reviewed値に、原本と対象量のモデル再構成で確認した計算値を加えます。元記録のstatus/tier/review_scopeは変えず、数値採用にnumerical_useを残します。正規結果の任意欄calculation_reportsはSHA-256→検証済み原文文字列のmappingです。共有JSON報告と、電子項・障壁の検証に必要なYAML入力を重複保存せず保持します。読込みは原文hash・対象/量/参照・モデル再構成と明示policyを再確認し、内部checkedラベルだけを信用しません。JSONの指数数値を数値として読み、JSON/YAMLとも重複キーを拒否します。保存後は元計算ディレクトリを開かずに整合検証できます。methods/providers/collections/recordのprefer/onlyは継続します。存在・同定・チャネル支持や精度保証は付加しません。対応対象はendpoints/thermal/levels、断熱電子項差、指定経路の電子障壁・零点補正障壁です。原入力・原軌跡・端点照合の必要情報を欠く報告には独立の審査または再計算が必要です。

計算原本として保存されたJSON報告も入力に対応します。calculation_reportsを直接扱う利用側は、全項目をJSONと決め打ちせず、hash照合後にJSON／安全なYAMLとして読み分けてください。通常の`view`・`records`は共通の読込み処理を使います。
