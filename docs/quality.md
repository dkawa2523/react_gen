# 品質確認

変更で影響を受ける結論を、入力を用意する側と結果を受け取る側から確かめます。候補生成なら供給と探索範囲、物性なら同じ対象・定義・条件の独立参照、文書なら読者が使うコマンドと開くファイルを確認します。この文書には確認方法を、[設定・引渡し](records/workflow.md)と[図](records/figures.md)の検証記録には各時点の実行条件と観測結果を置いています。

既存の仮想環境を使い、必要なら `python -m pip install -e ".[quality]"` で開発用依存を導入します。[対応Pythonと依存](../pyproject.toml)・[品質入口の実装](../tools/quality.py)・[開発指針](../AGENTS.md#変更ごとの進め方)

図の生成を通る検証では Node.js 18 以上を PATH に置きます。CIのPR検証はNode.js 22と `figures-png` を使用します。オフラインHTMLの実機試験は利用可能なChromiumまたはChromeで実行します。

## 検証が守る範囲

| 入口 | 確認する範囲 |
| --- | --- |
| `quality-pr` | Ruff、mypy、pytest、依存方向の検査。保存則、単位、適用範囲、結果の再読込み、独立した命題・量の扱いを関連テストで確認 |
| `quality-smoke` | 小さな弾性衝突とローカル係数で、直接解析・設定実行・照会・表・HTML・納品の一貫性を確認 |
| `quality-nightly` | `quality-pr` と同梱の `cases/*/case.yaml` の実行。各正規結果、CSV、終了コードと探索の完了状態を照合 |
| `quality-distribution` | コード配布物を用い、チェックアウト外の新しい環境から利用できることを確認 |

```powershell
.\.venv\Scripts\python.exe tools/quality.py quality-smoke
.\.venv\Scripts\python.exe tools/quality.py quality-pr
```

`quality-smoke` は配布例のAr基底状態と、試験用に値と適用域を指定した速度係数で実行します。研究用Registryの収録内容には依存せず、係数が設定実行・保存結果・引渡しで同じ対象と値を示すかを確認します。出力先は一時領域です。

`quality-nightly` は `build/nightly/` を作り直し、研究用Registryで `cases/*/case.yaml` を直接解析します。正規結果とCSVを再読込みし、探索完了なら終了コード0、上限による部分探索なら1であることを検査します。候補件数はその入力の探索結果であり、科学判断の検証には出典・適用条件・保存則を用います。[結果の整合](output_reference.md#保存結果の整合)

LinuxのPRジョブはPython 3.11、WindowsジョブはPython 3.12でネイティブRDKit、子プロセス、保存・配布の境界を確認します。定期ジョブはLinuxで構造・物性の任意依存を導入します。[PR・Windowsの実行定義](../.github/workflows/quality.yml)・[定期実行の定義](../.github/workflows/quality-nightly.yml)

科学モデルの変更には、対象・単位・参照点を揃えた独立の根拠と反例を使います。外部計算を変更した場合は実エンジンの版、設定、対象、原出力、確認範囲を作業記録に示します。[気相計算の検証](computation_design.md#検証)

## 衝突チャネルの文献ベンチマーク

このベンチマークが調べるのは、指定した供給と探索上限のもとで、文献の反応を候補としてどこまで表せるかです。生成前に定めたArとAr/CF₄の文献14行に対し、入射粒子の状態、生成物の量論、粒子の役割を比較します。使用したYAMLと参照行は `inputs/`、対応とその範囲は `report.md` に残ります。Node.jsと基盤を導入した開発ツリーのルートから新しい出力先を指定します。

```powershell
$benchmarkOut = Join-Path ([IO.Path]::GetTempPath()) ("reactgen-collision-" + [guid]::NewGuid().ToString("N"))
.\.venv\Scripts\python.exe benchmarks/collision_channels/run.py --out $benchmarkOut
Invoke-Item (Join-Path $benchmarkOut "report.md")
```

4件は中性基底ガスだけを供給する対照、2件はAr⁺の入射を明示した文献照合用の入力です。全入力で、保存した供給状態と衝突条件（入射粒子・標的・エネルギー・座標系）を実行時のYAMLと照合します。各文献行の反応物が実際に供給された粒子対に対応することも確認します。`input_case` は照合するYAMLのファイル名（拡張子を除く）を示し、未検出イオンの対照は `entrance_reference` で同じ入射対を参照します。全ケースでRegistryを使わず、文献行は解析後の比較にだけ渡します。14行の基準はArの粒子役割・励起区分と、CF₄の生成イオン・中性共生成物を区別します。Hartmannらの重粒子断面積の出典はPhelpsであり、光学線に関連する候補を数える際には同一枝の重複を確認できます。[入力条件](../benchmarks/collision_channels/inputs)・[比較対象と原典](../benchmarks/collision_channels/channels.json)・[照合処理](../benchmarks/collision_channels/compare.py)

Fisherらは入射Ar⁺の微細構造二準位に2対1の占有を仮定しています。CF₄の照合では基底Ar⁺・重心系20 eVを代表条件に使い、生成イオンの組成・電荷と中性共生成物の仮説を比較します。[Fisherらの原著](https://doi.org/10.1063/1.457969)・[入射ビームの記載（p. 2297）](https://tpc_gas.cfnssbu.physics.sunysb.edu/tpc_gas/Papers/Fisher.pdf#page=3)

`report.md` に各入力の探索範囲、Arイオン衝突の判定内訳、文献行ごとの対応、出典のエネルギー量、Fisherらの実験で未検出だった4イオンに対応する候補数、図とDNT表へのリンクを出します。未検出は測定条件に限った結果であり、候補の列挙だけから観測や不存在を判定できません。`summary.json` の `verdict_counts` は内在的なエネルギー収支（`energy`）と指定入射エネルギーでの必要条件（`collision`）を各ケースと図の対象集合について個別に数えます。衝突対と条件、該当する反応ID、参照・入力・結果のハッシュも同じファイルに保存します。保存ファイルを再読込みし、元素・電荷と供給からの探索深さを独立に照合します。図のID・判定件数も選択した反応に照らして確認します。比較の対象は指定範囲での候補列挙です。断面積や分岐比の検証には別の入力と参照量が必要です。

## Windowsの依存DLLの確認

任意依存を導入したあと、利用するPythonから必要なDLLと機能が読み込めるかを確認します。

```powershell
.\.venv\Scripts\python.exe -c "import rdkit; from rdkit import Chem; from rdkit.Chem import rdDistGeom, rdDetermineBonds; print(rdkit.__version__); print(Chem.MolToSmiles(Chem.MolFromSmiles('CCO')))"
```

DLLの読込みエラーが出る場合は、Pythonとパッケージの版・構成を確認します。OSによる拒否が疑われる場合は、同じ時刻のCode Integrityイベントと対象DLLを照合します。イベント3077は強制中のApp Control方針による拒否です。[Microsoftのイベント説明](https://learn.microsoft.com/en-us/windows/security/application-security/application-control/app-control-for-business/operations/event-id-explanations)

```powershell
Get-MpComputerStatus | Select-Object SmartAppControlState
Get-WinEvent -FilterHashtable @{LogName='Microsoft-Windows-CodeIntegrity/Operational'; Id=3077} -MaxEvents 20 | Select-Object TimeCreated, Message
```

Windows、WSL2、CIはそれぞれの環境で確認した結果として扱います。利用環境でのDLL許可と、必要な科学機能の動作を個別に確かめます。[RDKitの導入手順](https://www.rdkit.org/docs/Install.html)

## 配布物の確認

[配布物に含める範囲と出典条件](source_license_policy.md#現行版の配布範囲)を確認し、確定したソースで次を実行します。`quality-distribution` には `tarfile.data_filter` を備えた更新済みPythonと `[quality]` が必要です。

```powershell
.\.venv\Scripts\python.exe tools/quality.py quality-distribution
```

一時領域にsdistとwheelを作り、展開したsdistに開発者向けの文書や研究データが混入していないことと、同梱した文書の相対ファイルリンクがその配布物内で開けることを確かめます。基本依存だけの新しい仮想環境へwheelを導入し、チェックアウト外で3つのCLIを起動して取得先台帳を照会します。sdistの弾性散乱例で、設定実行、保存結果・CSVの検証、`needs`、HTML、受領用の端点差 `0 eV` の読込みまでを確認します。

公開用の成果物を確定する場合は `python -m build --outdir PATH` で出力し、ビルド元とファイル名、SHA-256を記録します。収録の定義は [MANIFEST.in](../MANIFEST.in) と [pyproject.toml](../pyproject.toml) にあります。
