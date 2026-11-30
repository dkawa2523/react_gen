# 外部データの作業領域

開発ツリーで取得した原本と変換した資料を保管する作業領域です。通常解析へ渡す資料は `--evidence` または設定の `evidence` に指定します。取得元と対応する量は、配布物にも含まれる [取得先台帳](../src/acquire/source_catalog.yaml) を `acquire sources` で照会します。

| 置き場所 | 内容 |
|---|---|
| `raw/`、`manifests/` | ローカルで取得した原本、取得情報とハッシュ |
| `snapshots/` | 変換した記録と対応する原本・数表 |

取得、照合、永続保存の手順は[データ取得・照合・採用](../docs/data_sources.md)を参照してください。原本や加工資料を配布するときは、出典別の条件と必要なnoticeを確認します。[収録データと配布条件](../docs/source_license_policy.md)
