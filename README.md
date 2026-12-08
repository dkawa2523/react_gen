# plasma-reactgen

ガスと供給粒子から反応候補を生成し、プラズマモデルや熱流体モデルに渡す反応セットを作ります。各反応について、参加状態、保存則、エネルギー収支、使える物性値とその根拠をたどれます。反応頻度や装置内の組成を求めるには、利用先のモデルで速度式・輸送・境界条件などを与えます。

## はじめる

![Feed and candidate generation at the top; eight assessment layers in the centre, crossed by five candidate strands that carry pass, fail, unknown or not-applicable marks; evidence sources on the left and Psi4 operations on the right of each layer; a selection funnel leading to delivery.yaml and the receiving model, with every candidate saved in result/.](docs/figures/00_overview/00_overview.svg)

供給から生成した反応候補は、中央の判定レイヤーを順に通ります。各レイヤーはすべての候補に結論を付けます。左は各レイヤーが読む資料、右は値を補えるPsi4の計算です。選定を通った反応だけがモデル用の `delivery.yaml` に入ります。各レイヤーの責務と資料・計算の対応は[図の解説](docs/figures/00_overview/README.md)にあります。生成規則・判定の詳細や論文向けの図は[図版の一覧](docs/figures/README.md)から開けます。

まず、電子と基底状態のArの弾性散乱を1件調べます。この設定で要求する量は、生成物から反応物を引いた0 Kの参照端点差 **0 eV** です。この弾性枝では同じ状態が保たれるため、全内部エネルギー差も0 eVになります。この例の状態資料は設定と一緒に配布されています。[弾性散乱の入力](cases/elastic/config.yaml)

Python 3.11以上を使います。この例はHTMLの図も出力するのでNode.js 18以上をPATHに置きます。PowerShellでソースのルートから次を実行してください。既に環境があればそのPythonを使えます。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\Activate.ps1
rgen check --config cases/elastic/config.yaml
rgen run --config cases/elastic/config.yaml --out elastic_result
rgen needs elastic_result --format text
rgen export elastic_result --out elastic_handoff
```

`elastic_result/delivered/reactions.csv` に反応式、`elastic_handoff/delivery.yaml` に端点差の値・単位・根拠が入ります。`needs` は、実行した判定のうち納品の必須条件に含めていない量や根拠の不足も示します。この例ではチャネルの裏付け資料や熱化学資料が不足していても、要求した端点差の引渡しは完了します。実行と引渡しの出力先には、それぞれ新規または空のディレクトリを使います。

以下は開発ツリーでの使い方です。wheel・ソース配布物から始める場合の収録範囲と実行例は[配布版の案内](README.txt)にあります。環境の有効化やランチャーの起動が難しい場合、上記のPythonに `-m reactgen.cli` を渡すと `rgen` と同じコマンドを実行できます。

## 入力

反応セットを作るときは、**供給する粒子、探索する範囲、判定、引渡しに必要な量**を決めます。例えば開発ツリーのルートに次の内容を `my_ar.yaml` として置くと、Arと電子から深さ3まで探索します。電離で生じたAr⁺は後続のイオン衝突に参加できます。

```yaml
case: {gases: [Ar], supplies: [e]}
exploration: {limits: {max_depth: 3, max_atoms: 1}}
data: {initial: [registry]}
delivery: {level_resolution: resolved}
```

`max_atoms: 1` は自動生成する生成粒子1個の原子数上限です。Ar⁺とArの衝突は扱えますが、Ar₂の生成を調べるには上限を広げます。省略時のAr＋電子の上限は2です。深さは供給からたどる反応の段数です。深さ1の中性反応にも、同じ入射対から異なる励起準位・準位群に至る候補が並びます。候補数には未同定状態の仮説も含まれます。[標準Ar設定](config.yaml)・[候補と物理的な判定の関係](docs/reaction_judgment_matrix.md)

### 探索する反応と判定を選ぶ

| 決めたいこと | 入力欄と使い方 |
|---|---|
| 最初に何が存在するか | `case.gases` に中性基底ガス、`case.supplies` に電子・イオン・励起粒子などの供給を指定します。反応式を自分で候補に加える場合だけ `case.explicit_reactions` を使います。 |
| どこまで探索するか | `exploration` で衝突区分、過程、深さ等の上限を決めます。後段で使いたいイオンが系内で生成される場合は、その生成過程も探索に含めます。 |
| 何をどの順で調べるか | `assessments` に段を順に記述します。既定は状態整合 → 熱力学 → エネルギー → 反応資料の照合。状態表現・保存則・式の整合は常時検査します。既定段の設定変更には `configure`、任意段の末尾追加には `append` を使えます。 |
| どの資料・計算を使うか | `data.initial` に読む資料のパス、`data.operations` に許可する補完操作を指定します。熱力学・エネルギー段の `methods` で量ごとの資料・計算・採用方法を選びます。`calculations` は計算に使う状態入力と共通設定です。 |
| 何を渡し、何を表示するか | `delivery` で採否条件と必要な量、`output` で出力先と図を選びます。`views` を省いても、候補・判定・採否のCSVと正規結果は保存されます。 |

内在的なエネルギー収支は始状態・終状態と許されるエネルギー交換から評価できます。実験条件における必要条件を比較したい場合に、任意の `collision` 段で入射粒子・標的・エネルギー・座標系を与えます。断面積と速度係数の段も任意です。反応資料・断面積・速度係数はいずれも読み込んだ記録を照合します。[段ごとの設定・判定名](docs/input_reference.md#判定レイヤー別の入力)

### 目的に合う設定例

| 目的 | 入力例と読み方 |
|---|---|
| 電子・イオン・中性衝突を各段で調べる | [Arの全判定例](cases/ar/assessment_flow.yaml)は内部Registryを先に照合し、電子項が足りない場合にNIST ASDを使います。Arの電離エネルギーは資料値と今回のPsi4計算値を別々に記録し、資料値を採用します。 |
| 特定過程だけに断面積を要求する | [Hの混合反応系](cases/h_mixed/config.yaml)は電子電離に断面積曲線を要求し、イオン・中性の弾性反応も納品対象に含めます。この入力では曲線を引き渡せますが、電子電離の40 eVでのエネルギー判定は未確定です。必要な根拠は `candidates/judgments/collision.csv` に記録されます。 |
| 標準反応量を使う | [H₂解離](cases/h2_thermochemistry/config.yaml)は500 K・標準圧100 kPaのΔH°と各種のNASA7熱関数を要求します。[H₂とN₂の例](cases/h2_n2_thermochemistry/config.yaml)は共通計算設定を使い、H₂だけ基底関数と採用方法を変えます。ΔH°とΔG°を組で渡す指定は、採用した両成分の状態・量論・温度・標準圧・参照基準・モデルを照合します。 |
| 供給や反応を仮定せず状態量を求める | [Fの電離エネルギー](cases/f_ionization_energy/config.yaml)は `delivery.quantities.targets` で状態と量を直接指定します。既に生成される特定反応の量もこの欄で有向式や反応IDを指定できます。 |

上の3例の実行結果です。Arでは深さ1の電離で生じた2種類のAr⁺が深さ2の衝突相手になり、電離エネルギーはNIST ASDの資料値と今回のPsi4計算値を並べて資料値を採用します。Hでは4候補がすべて選ばれ、断面積を要求した電離枝だけに数表が付きます。H₂解離では8温度点のΔH°・ΔG°を組で引き渡し、JANAF表と比べています。

| [図10　Arの全8チャネルと電離エネルギー](docs/figures/10_argon_channels/README.md) | [図8　Hの4候補と電離断面積](docs/figures/08_hydrogen_trace/README.md) | [図11　H₂解離のΔH°・ΔG°](docs/figures/11_thermochemistry/README.md) |
|---|---|---|
| ![探索深さ別のArの全8チャネルと、基底状態間の第一電離エネルギーの資料値・計算値](docs/figures/10_argon_channels/10_argon_channels.svg) | ![水素と電子の供給から生成した全4反応の判定と、電離枝の断面積](docs/figures/08_hydrogen_trace/08_hydrogen_trace.svg) | ![500から4000 Kまでの水素解離の標準反応エンタルピー・ギブズエネルギーとJANAF表との差](docs/figures/11_thermochemistry/11_thermochemistry.svg) |

Psi4を使う例には、選んだ計算法を実行できる環境が必要です。分子構造の照合にRDKitを使う場合は `python -m pip install -e ".[structure]"`、ローカル物性ライブラリには `".[thermo]"` を使います。[気相計算の導入と対象](docs/computation_design.md)・[取得先の対象・照合条件](docs/data_sources.md)

## config.yaml から実行する

自分の設定を確認するには `check` を使います。判定順と使える命題、資料の出典、計算設定を実行前に確認できます。ファイルの相対パスは設定ファイルを基準に解決し、CLIの `--out` は実行時の作業ディレクトリを基準にします。

```powershell
rgen check --config my_ar.yaml --show-assessments --show-sources
rgen run --config my_ar.yaml --out ar_result
rgen needs ar_result --format text
```

`run` は初期資料で評価し、設定した取得・計算を実行して、採否と要求量を確定します。資料と計算の両方を指定した判定では、先に資料値が得られても指定した計算を試みます。実行が未完了の終了コード1なら、`needs` で探索の打切り、量の不足、操作の失敗を確認し、使える反応と量は `export` で受け取れます。入力不正などは終了コード2です。[実行記録と完了条件](docs/output_reference.md#実行記録)

候補集合だけを手元の資料で調べる場合は `rgen analyze --input cases/ar/case.yaml --evidence registry --out ar_candidates` を使います。直接解析は納品の選択を行わず、出力の直下に `result.yaml` を保存します。

## 結果と経路

| `run` の結果について知りたいこと | 最初に開く場所 |
|---|---|
| 採用した反応式と、各候補の採否理由 | `delivered/reactions.csv` と `selection.csv` |
| 電子・イオン・中性衝突の件数と枝 | `families/summary.csv` と同じフォルダーの `electron.csv`、`ion.csv`、`neutral.csv`。表面過程には `surface.csv` |
| 何段目で何が成立し、何が未確定か | `candidates/judgments/` の各表。反応式・IDで同じ候補をたどる |
| 方法別の値・根拠、実行した取得・計算 | 科学量は `candidates/result.yaml`、操作・成否・成果物参照は `run.yaml` |
| 採用量を別の環境に渡す | `rgen export` で作ったディレクトリ全体。入口は `delivery.yaml` |

![正規結果 candidates/result.yaml を中心に、設定・資料・計算記録から入る情報と、確認用のCSV、モデル用の引渡しファイルへの対応](docs/figures/07_record_flow/07_record_flow.svg)

表と引渡しファイルは、全候補の判定・量・採否をまとめた正規結果 `candidates/result.yaml` から作られます。判定表と採否表は確認用、`rgen export` が書き出す `delivery.yaml` はモデル用です。`run.yaml` は試みた操作と成果物を記録する実行記録です。[図7の解説](docs/figures/07_record_flow/README.md)

### 保存結果の確認とPythonでの照会

保存済みの反応について、`records` に表の `id` と調べたい量を渡します。例えば最初の弾性散乱例では、次のコマンドで同じ反応の端点差とその定義を読めます。

```powershell
$reactionId = (Import-Csv elastic_result/delivered/reactions.csv | Select-Object -First 1).id
rgen records elastic_result --target $reactionId --quantity state_energy_difference_eV --format text
```

受領側は次のように数量と単位を取得できます。数表を受け取った場合は同じ納品ディレクトリ内のファイルを、軸と適用域を確認して使います。旧形式の実行記録・納品物から再開する場合は、元のケースと根拠資料で新たに実行し、引渡しを作成してください。[引渡しの公開仕様](docs/output_reference.md#反応セットと科学量の引渡し)

```python
from pathlib import Path
from reactgen.delivery import read_delivery

delivery = read_delivery(Path("elastic_handoff"))
for quantity in delivery["quantities"].values():
    if "value" in quantity:
        print(quantity["request"]["quantity"], quantity["value"], quantity["unit"])
```

### 図で調べる

弾性散乱例では `elastic_result/figures/index.html` を開きます。全候補を確認するには、HTMLで全候補の集合を選び、検索・衝突区分・経由状態・終点の絞り込みを解除してください。反応を独立したノードで示す二部図で図葉を順に開くと、多体反応も含めて確認できます。全件を表で読むには `candidates/reactions.csv` を開きます。

状態間の流れは `state-network`、共反応物と量論は `reaction-network`、経路の端点エネルギーは `energy-profile`、原子の束縛準位は `level-diagram`、判定内訳は `screening-outcomes` を使います。単体図はSVGで保存でき、根拠のある端点だけを描画する図では省略の理由を確認できます。HTMLを別の端末へ移すときは `figures/` ごと渡します。[図の対象範囲と出力](docs/output_reference.md#補助表図)

```powershell
rgen view ar_result --kind reaction-network --scope candidates --family ion --out ion_figures
```

## 資料の追加と開発

分子の構造や原子の電子項が足りない場合は、`acquire sources --for Ar electronic_state_assignment` のように取得先の対応量を確認できます。次の実行で読ませる資料は `data.initial` へ指定します。保存済み反応への追加資料の照合は `rgen ingest`、Registryへの登録は `rgen adopt` が担当します。資料を取得しただけで候補や供給粒子が増えることはありません。[取得と採用の手順](docs/data_sources.md)

| 読者の問い | 説明の正本 |
|---|---|
| どんな入力を受け付けるか。保存した図・判定・納品の各項目は何を意味するか | [入力仕様](docs/input_reference.md)・[出力仕様](docs/output_reference.md) |
| どの物理命題をどんな条件で判断できるか | [反応過程と科学判断](docs/reaction_judgment_matrix.md)・[気相物性の計算法と受入条件](docs/computation_design.md) |
| 自分の資料をどう記述するか。出典や配布可能な範囲はどこで確認するか | [科学記録の形式](docs/registry_data_guide.md)・[研究用Registryの出典](registry/SOURCES.md)・[配布条件](docs/source_license_policy.md) |
| 機能を拡張するには、どの処理を変更し、何を確かめるか | [現行設計](docs/core_design.md)・[品質確認](docs/quality.md)・[開発指針](AGENTS.md) |
| 設計をどんな入力・反例で確かめたか | [設定・引渡しの検証記録と今後のデータ管理](docs/records/workflow.md)・[可視化の検証記録](docs/records/figures.md) |
