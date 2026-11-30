# 品質確認

開発中は、変更が触れる境界に合う入口を選びます。依存と対応Pythonは [pyproject.toml](../pyproject.toml)、実行内容は [tools/quality.py](../tools/quality.py) にあります。既存の仮想環境を使い、必要なら `python -m pip install -e ".[quality]"` で開発用依存を導入します。[開発指針](../AGENTS.md#変更ごとの進め方)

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

`quality-smoke` の出力先は一時領域です。外部取得や量子化学エンジンを使わず、保存した値の対象・単位・条件と、公開入口の対応を検証します。文書のコマンドを確認するときも、対象に合う既存例を一時出力へ実行します。

`quality-nightly` は `build/nightly` の出力を実行時に置き換えます。探索が上限で終わる例では、診断エラーがなく、終了コード1と検証可能な部分結果が揃えば受理します。候補件数は実行記録として確認し、科学判断は出典・適用条件・保存則で検証します。[結果の整合](output_reference.md#保存結果の整合)

開発ツリーの `.github/workflows/quality.yml` では、LinuxのPRジョブがPython 3.11で `quality-pr` を実行します。WindowsジョブはPython 3.12でネイティブRDKitの読込み、子プロセスや原本・保存結果の境界、通常利用、配布物を確認します。`quality-nightly.yml` の定期ジョブはLinuxで構造・物性の任意依存を導入し、nightlyと配布物の検査を実行します。

科学モデルの変更には、対象・単位・参照点を揃えた独立の根拠と反例を使います。外部計算を変更した場合は実エンジンの版、設定、対象、原出力、確認範囲を作業記録に示します。[気相計算の検証](computation_design.md#検証)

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

一時領域にsdistとwheelを作り、基本依存だけの新しい仮想環境へwheelを導入します。チェックアウト外で3つのCLIを起動し、取得先台帳を照会します。展開したsdistに含まれる弾性散乱の例で、設定実行、保存結果・CSVの検証、`needs`、HTML、受領用の端点差 `0 eV` の読込みまでを確認します。

公開用の成果物を確定する場合は `python -m build --outdir PATH` で出力し、ビルド元とファイル名、SHA-256を記録します。収録の定義は [MANIFEST.in](../MANIFEST.in) と [pyproject.toml](../pyproject.toml) にあります。
