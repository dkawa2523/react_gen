# plasma-reactgen

指定したガス・供給粒子・物理条件から、プラズマや反応流体のモデルに渡す反応セットを用意します。電子・イオン・中性粒子の気相衝突を中心に、候補反応、条件付き経路、判定根拠、利用可能な科学量を保存します。

候補探索、反応に必要な物理条件の判定、指定した量の充足はそれぞれ確認できます。探索で見つかった枝の反応頻度や、受領した反応セットを使った装置・流体の計算は、利用側のモデルで扱います。[反応過程と判定の根拠](docs/reaction_judgment_matrix.md)

| 目的 | 入口 |
| --- | --- |
| 供給と条件から反応候補を調べる | [`rgen analyze`](#入力) |
| 反応セットに必要な量を指定する | [`rgen run`](#configyaml-から実行する) |
| 保存した判定・値・経路・不足を確認する | [`rgen needs`・`records`・`view`](#保存結果の確認とpythonでの照会) |
| 採用した反応と量を別の環境へ渡す | [`rgen export`](#反応セットと科学量を引き渡す) |
| 原本を変換・照合して次回の解析に使う | [`acquire`・`rgen ingest`・`rgen adopt`](#証拠を追加する) |
| 必要な気相物性を求める | [`rgen-compute`](docs/computation_design.md) |

## はじめる

Python 3.11以上を使います。次のPowerShell例はリポジトリまたはソース配布物を展開したディレクトリで実行します。`py -3.12` の版は導入済みの対応版に合わせます。既存の仮想環境がある場合は、そのPythonを使います。

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install .
.\.venv\Scripts\python.exe -m reactgen.cli run --config cases/elastic/config.yaml --out elastic_result
.\.venv\Scripts\python.exe -m reactgen.cli needs elastic_result --format text
.\.venv\Scripts\python.exe -m reactgen.cli export elastic_result --out elastic_handoff
```

この設定は電子と基底Arの弾性散乱を調べ、同じ参加状態が保たれる枝の端点差 `0 eV` を要求します。研究用Registry、外部取得、量子化学エンジンを用意せず実行できます。`elastic_result/run.yaml` に実行状況、`elastic_result/result/result.yaml` に反応と量の正規結果、`elastic_handoff/delivery.yaml` に受領用の値と条件が入ります。[配布物の収録範囲](docs/source_license_policy.md#現行版の配布範囲)

以降のCLI例は導入した仮想環境を有効にして実行します。実行ファイルを起動できないWindows環境では、同じPythonから `-m reactgen.cli`、`-m acquire.cli`、`-m reactgen_compute.cli` を使えます。

構造の検証・編集やETKDG初期座標が必要な場合は `python -m pip install -e ".[structure]"`、化学物性ライブラリから取得する場合は `python -m pip install -e ".[thermo]"` を使います。[Windowsの依存DLLの確認](docs/quality.md#windowsの依存dllの確認)・[気相計算エンジンの構成](docs/computation_design.md#実行方法)

解析、設定実行、取得、独立計算では、出力先に新規または空のディレクトリを指定します。

## 入力

候補探索に必要な最小の指定は中性基底ガスのリスト `gases` です。入射させる電子・イオン・励起粒子は `supplies` に追加します。例えば `rgen analyze Ar --supply e --out quick_result` はガスと電子を明示する最小のCLI例です。条件や反応範囲を指定するときは入力YAMLを使います。

| 指定 | 結果への作用 |
| --- | --- |
| `gases`、`supplies` | 探索と経路の起点となる状態 |
| `conditions` | 量の計算や物理判定に使う入射対、衝突エネルギー、ガス温度、熱化学の標準圧など |
| `screening` | 探索する反応の区分・過程と、任意判定の実行順 |
| `limits` | 深さ、状態数、反応数や試行数などの有限探索の上限 |
| `reactions`、`structures` | 個別に調べる式と過程、対象の構造 |
| `--evidence PATH` | 解析で使うRegistry、snapshot、overlay。複数指定可 |
| `data_selection` | 対象と条件が合い、利用資格のある記録から出典を優先・限定 |

開発ツリーの [Arの入力](cases/ar/case.yaml) は、供給した電子と基底Arの衝突を重心系17 eVで調べます。指定資料を使って実行すると反応表が `result/reactions.csv` に保存され、経路図は2番目のコマンドが示すファイルから開けます。

```powershell
rgen analyze --input cases/ar/case.yaml --evidence registry --out result
rgen view result --kind pathway --target 'Ar+@ground'
```

量や判定が用いる条件は対象と合わせます。例えば `collision_energy_frame: com` は重心系です。実験室系からの換算が必要なときは、入射粒子・標的・標的静止の前提と質量が必要です。複数の入射対に異なる条件を与える場合は `conditions.collision_pairs` を使います。[条件と適用範囲](docs/output_reference.md#計算と経路)

### 探索する反応と判定を選ぶ

`screening.families` と `screening.processes` の両方を指定すると、両方に合う反応を探索します。例えば `electron:ionization` は電子による電離、`elastic` は対象区分の弾性散乱です。省略した欄にはその絞り込みがかからず、空リストでは該当範囲が空になります。後続の経路が必要なら、中間状態を作る過程も範囲に含めます。

保存則と宣言過程の式形の整合は基本の判定です。既定の任意判定は `state`、`thermochemistry`、`energy` です。`energy` を実行する場合は `state` を先に置きます。資料による反応支持や数値利用の判定は `reaction_evidence`、`kinetics` で選びます。設定実行で明示した必要量は、これらの任意判定と独立に評価されます。[判定の責務](docs/core_design.md#科学判断の境界)

電子が系内で生成された場合は、その枝の登録後に電子衝突を展開します。探索上限に達した部分結果には打切り理由が付きます。指定範囲に該当枝がなかった場合と、指定した過程の探索が未完了の場合を区別できます。[過程の一覧と適用範囲](docs/reaction_judgment_matrix.md)

### 調べる反応式を追加する

個別に確認したい式は入力の `reactions` に追加します。粒子は空白を含む ` + `、反応の向きは ` -> ` で区切ります。`process` は物理的な変換を指定します。

```yaml
reactions:
  - equation: 'e + Ar -> Ar+ + 2 e'
    process: ionization
```

反応物が供給から揃う場合は、同じ探索範囲内で後続候補にもつながります。未到達や探索上限で展開されない明示式も個別に判定できます。個別準位、集約状態、構造・同位体で区別する状態には、対象に合う状態IDを指定します。[状態・反応の記法](docs/registry_data_guide.md#対象と反応)・[明示反応の実行例](docs/reaction_judgment_matrix.md#実行例)

## config.yaml から実行する

モデルに渡す量が決まっている場合は、`run` の設定に候補入力と要求をまとめます。[開発ツリーのconfig.yaml](config.yaml) はArの同梱資料を使い、参加状態の質量と反応の端点差を要求する例です。`case` と `evidence` の相対パスは設定ファイルの位置を基準にします。

```powershell
rgen run --config config.yaml --out run_result
rgen needs run_result --format text --detail
```

| 欄 | 指定する内容 |
| --- | --- |
| `case` | 入力YAMLのパス、または同じ入力欄を持つインライン設定 |
| `evidence` | 解析の初期資料 |
| `requirements.states`、`requirements.reactions` | 反応集合に必要な参加状態の量と反応量 |
| `requirements.targets` | 個々の状態・反応の量。定義、関連状態、参照条件も指定可 |
| `providers` | 取得・計算の明示操作。実行順、対象と入力、`missing`／`always` を指定 |
| `persist` | 今回の補完で導入した記録の永続保存先 |
| `output.selection` | 保存済み判定による採否と、重複する群・成分の扱い |

候補だけを求めるときは `requirements: {}` を指定します。集合を対象とする量要求は、対象が空なら理由付きで未完了になります。独立した量の指定には、例えば `requirements.targets: {ar_mass: {target: Ar, quantity: mass_amu}}` を使えます。

初期資料は `evidence` で決まります。実行中に追加した量は、完全要求に対応する資料と必要な依存資料を使って再解析します。永続保存先の資料を次回使う場合も、その回の `evidence` へ明示します。比較のため同じ資料を使うときは、元の `run.yaml` にある入力ハッシュと、追加資料の成果物参照を確認します。[設定と実行記録の仕様](docs/output_reference.md#設定実行と必要量の照会)

`run` の完了は、指定した要求と納品範囲についての結果です。通常の未完了や補助出力が部分公開となった実行は終了コード1、入力・実行エラーや正規結果を保存できない場合は2です。終了コード1の場合は保存先と `needs` を確認します。[判定と終了コード](docs/output_reference.md#設定実行と必要量の照会)

### 反応セットと科学量を引き渡す

`rgen export RUN --out HANDOFF` に設定実行の出力先を渡します。受領者には納品ディレクトリごと渡します。`delivery.yaml` に採用した反応、要求量、値・単位・条件・出典が入り、採用した数表は同じ成果物内の相対参照から開けます。

| 開発ツリーの入力例 | 要求する量と条件 |
| --- | --- |
| [水素の電子衝突電離](cases/h_ionization/config.yaml) | 指定の入射対・条件に照合し、断面積曲線の数表と適用域を引き渡す |
| [水素分子の熱化学](cases/h2_thermochemistry/config.yaml) | 500 K・標準圧100000 Paの `H2 -> 2 H` の標準反応エンタルピーと、参加種のNASA7熱関数 |

各例は `rgen run --config PATH --out RUN` で生成し、`rgen export RUN --out HANDOFF` で渡します。断面積の表はエネルギー軸・単位・適用域を確認します。速度係数として利用する場合には、その用途の分布と変換が必要です。熱化学量は式の規格化、温度、標準圧と一緒に使います。

Pythonでは引渡し先のディレクトリを指定します。

```python
from pathlib import Path
from reactgen.delivery import read_delivery

delivery = read_delivery(Path("elastic_handoff"))
for quantity in delivery["quantities"].values():
    print(quantity["request"]["quantity"], quantity["value"], quantity["unit"])
```

[引渡しの公開仕様](docs/output_reference.md#反応セットと科学量の引渡し)・[熱化学量の定義と出典](docs/output_reference.md#熱化学値と出典)

## 結果と経路

直接解析は出力先の `result.yaml`、設定実行は `result/result.yaml` に正規結果を保存します。反応と状態のCSV、判定表、図は、その結果と同じ反応ID・状態IDを参照します。有限探索が部分終了した直接解析は終了コード1となり、保存結果から調べた範囲を確認できます。[正規結果と補助表](docs/output_reference.md#正規結果)

### 保存結果の確認とPythonでの照会

```powershell
rgen needs result --format text --detail
rgen records result --target 'Ar@ground' --quantity mass_amu --format text
rgen view result --kind network
rgen view result --kind csv --process ionization --require element_charge_conservation=pass
```

`needs` は不足の理由と次の作業、`records` は値と使用した出典、`view` は一覧・図・経路を表示します。設定実行の出力先を渡した場合、`view` は既定で納品集合、`needs` は要求範囲を使います。どちらも `--scope candidates` で全候補を確認できます。直接解析の結果では全候補が既定です。

Pythonで解析する場合は `Case` と `EvidenceCatalog` を `reactgen.pipeline.analyze` に渡し、返された `AnalysisResult` の `query(DataRequest(...))` から対象の量を照会します。別条件や量の定義は要求へ明示します。[量の指定と採用条件](docs/output_reference.md#数値の採用要求)

### 図で調べる

| 確認したいこと | `rgen view result` の指定 |
| --- | --- |
| 保存した判定の内訳 | `--kind judgment --judgment energy` |
| 入射対ごとのエネルギー余裕 | `--kind energy` |
| 供給から目的状態へ至る経路 | `--kind pathway --target 'Ar+@ground'` |
| 反応を検索し、参加状態と根拠を辿る | `--kind network` |

反応表と経路に同じ `--require` や `--require-available` を指定すると、経路も選ばれた枝の中で全反応物への到達性を求めます。既定の条件付き経路では指定条件で反証された枝や状態を外し、未確定の理由を保持します。保存済みの必要条件を確認できた枝に絞る場合は `--checked` を指定します。供給を追加して候補自体を増やすには、新しい `supplies` で解析します。[経路・条件・判定の仕様](docs/output_reference.md#計算と経路)

### DNT向けのイオン・中性衝突の前処理

`rgen view RESULT --kind dnt` にイオン・中性粒子の対象枝を含む保存結果を渡すと、粒子対、枝、物性と計算の根拠を取り出せます。ソルバーへ渡す際は、状態範囲と採用した枝を確かめ、利用側で物性の選択と入力形式の変換を行います。[DNT出力の形式](docs/output_reference.md#dnt向けの出力)

## 証拠を追加する

まず `acquire sources` で取得元と対応量を確認します。取得や原本の変換で得たsnapshotは、保存結果に `rgen ingest SNAPSHOT --result RESULT --out REVIEW_DIR` で照合できます。照合済みの `overlay.yaml` は次回解析の `--evidence` に指定し、保留は同じ案件の `review_queue.yaml` から確認します。Registryへの永続保存は `rgen adopt` で指定します。[取得・照合・保存の手順](docs/data_sources.md)

参照用の記録と、候補の状態・チャネルを定義する資料は区別します。資料を取得した事実だけで探索の供給は増えません。断面積や速度係数の照合は保存結果を起点とします。物理判定に別の資料を用いる場合は、その資料を指定して新しい出力先で解析します。[候補定義と出典の記入方法](docs/registry_data_guide.md)

既存Registryから質量近似や条件の揃った0 K形成量を派生させる操作は `rgen derive`、不足する気相物性を独立計算で補う操作は `rgen-compute` を使います。[派生量の作成](docs/data_sources.md#派生量の作成)・[独立計算の構成と適用範囲](docs/computation_design.md)

## 既存データと開発

| 読む目的 | 参照先 |
| --- | --- |
| 実装の担当と処理の流れを理解する | [現行設計](docs/core_design.md) |
| 保存形式・設定・照会条件を確認する | [公開出力仕様](docs/output_reference.md) |
| 反応ごとの判定・適用範囲・科学的根拠を調べる | [気相反応の対応範囲](docs/reaction_judgment_matrix.md) |
| 新しい原本を変換し、同定・保存する | [データ取得・照合・採用](docs/data_sources.md) |
| 科学資料の型・単位・出典を書く | [科学記録とRegistry](docs/registry_data_guide.md) |
| 収録資料の適用条件と配布条件を確認する | [出典と配布条件](docs/source_license_policy.md) |
| 計算モデルを選び、その値の受入条件を確認する | [独立した気相計算](docs/computation_design.md) |
| 実装を変更し、確認方法と範囲を決める | [開発指針](AGENTS.md)・[品質確認](docs/quality.md) |
