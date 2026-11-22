# 品質確認

依存関係と対応Pythonは `pyproject.toml`、実行内容は `tools/quality.py` を正とします。既存の仮想環境を使用し、無ければREADMEに従って作成します。

```powershell
.\.venv\Scripts\python.exe tools/quality.py quality-pr
```

この入口はRuff format/check、mypy、pytest、import-linterを実行します。CIもPython 3.11で同じ入口を使います。

開発中に通常の入出力だけを短時間で確認する入口もあります。

```powershell
.\.venv\Scripts\python.exe tools/quality.py quality-smoke
```

`quality-smoke`は一時ディレクトリでconfig実行と直接解析の一致、`needs`、CSV・ネットワークの再生成、保存結果の再読込みを通します。さらにローカルの審査済み係数を使い、全任意判定を省いた設定実行でも、要求した値・単位が正規`quantity_results`に残り、`delivery`の反応IDと納品ファイルが一致することを確認します。取得や外部計算は起動しません。
`quality-nightly` はquality-prに加え、付属caseを現行の`analyze --input ... --evidence registry`で実行し、
その実行で生成した正規結果とCSVを検証して `build/nightly` へ保存します。終了コード1は、エラー出力がなく、正規結果に探索未完了が記録され、CSVまで検証できた場合に受理します。

CIの通常ジョブは基本依存で動かし、定期ジョブでは `[structure,thermo]` を導入して実構造と任意の物性取得経路を検査します。任意依存を使うテストは実行前に依存の有無を確認し、処理の例外や取得結果の不一致はテストの失敗として扱います。

RDKitの実装を検証するときは、`from rdkit import Chem` が成功する環境で同じ品質チェックを実行します。Windowsの実行制御がネイティブDLLを拒否する場合、既存のWSL2上でもLinux版RDKitによる構造照合と保存・再読込みを確認できます。WSL2での検証結果はLinux版の動作範囲です。Windowsでの実行には、その環境のポリシーが許可する配布物が必要です。[RDKit公式の導入手順](https://www.rdkit.org/docs/Install.html)・[Windowsの実行制御イベント](https://learn.microsoft.com/en-us/windows/security/application-security/application-control/app-control-for-business/operations/event-id-explanations)

変更に応じた検証と差分レビューの進め方は[開発指針](../AGENTS.md#変更ごとの進め方)に置きます。

## 検証が守る範囲

| 確認 | 守るもの |
|---|---|
| 科学判定・計算のテスト | 保存則、単位、既知の極限、出典・条件の不一致で結果がどう変わるかを確認する。任意判定を省いても必要量が同じ根拠で評価され、独立した質的主張と数値の不足が混ざらないことを確認する |
| 入出力のテスト | 通常の入口から、完全要求・採用方針・値・原記録と単一の納品判断を保存、再読込み、表・図で辿れることを確認する。失敗時の保全、参照切れ、現行形式は境界ごとに代表例を残す |
| 依存関係の契約 | 解析から表示・書込みへの依存、表示から解析・証拠読込みへの依存、通常処理から外部取得への依存を検出する。内部モジュールの順番は実際の責務に合わせて変えられる |
| 利用時の診断 | 科学判定が返した理由と必要作業を保存し、`needs` と集計はその情報を投影する。ファイル形式・参照の検証は保存境界で扱う |

異なる故障を検出する検査は分け、同じ検証節に同じ理由で失敗する入力や、内部メソッドの存在・説明文・候補件数だけを固定する検査は整理します。[判定と診断の責務](core_design.md#正規結果経路表示)・[公開結果の整合](output_reference.md#保存結果の整合)

形式12の検証では、完全要求のkey・適用点・参照・採用記録と全引用記録の整合、候補外量の保存、要求の違う値の混同を確認します。納品は対象範囲のcoverage、必要量、人口表現、最終集合内のAND到達性から同じ完了を返します。群の供給を成分へ配分しないこと、群だけの後段を成分へ接続しないこと、候補のみ・独立量照会の完了を反応数で決めないことも対象です。

生成では、状態名の符号と明示核種を生成物まで保持し、新規枝がない境界を深さ打切りにしないことを確認します。外部計算の変更では、対象量を実エンジンで求め、原本・参照条件・独立した根拠と照合します。実施記録はその変更の作業説明へ置き、通常の品質入口へ重いエンジン実行を一律に追加しません。

## 配布物の確認

確定したソースから、品質検査と時間を分けて新しい出力先へwheelとsdistを作ります。`python -m build --outdir PATH` ではsdistを作り、その展開内容からwheelをビルドします。`MANIFEST.in` がsdist、`pyproject.toml` がwheelの収録を定義します。

- sdistでRegistry本体・数表・帰属とnotice、文書、入力例、取得先台帳、fixture、検証工具を確認します。ローカルの作業出力と外部の取得原本は同梱対象外です。[出典・配布条件](source_license_policy.md)
- wheelを新しい仮想環境へインストールし、`python -m pip check` を実行します。リポジトリ外から、sdistを展開した `registry` を絶対パスで指定して `rgen check --registry PATH` と `rgen analyze Ar --supply e --evidence PATH --out RESULT` を実行します。続けて `rgen needs RESULT`、CSVの再生成、HTMLの表示を確認します。
- 確認したwheelとsdistのファイル名、SHA-256、ビルド元のコミットを記録します。
