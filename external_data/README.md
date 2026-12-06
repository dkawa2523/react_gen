# 外部資料の作業記録

開発時に取得した原本と、取得時点の要求・応答を保存する場所です。どのサービスに何を問い合わせ、何が返ったかを確認する際に使います。

| 場所 | 保存した内容 |
|---|---|
| `raw/pubchem/` | 取得時の対象ごとのCID照会、物性、同義語のJSON応答 |
| `snapshots/pubchem_species.yaml` | 取得時の検索名・CID・組成・別名などをまとめた `schema_version: 1` の記録 |
| `snapshots/*required*.yaml` | ATcT・NISTについて作成した要求の記録。`snapshot_request` とその時点の `required_records` を保持 |

解析用の共通snapshotには `snapshot_version: 3`、`kind`、`records` を指定します。上表のファイルは当時の記録として読み、現在の解析には、対象と出典を確認して作成した共通snapshot、照合済みoverlay、または研究用Registryを `data.initial` や `--evidence` で明示します。作業ディレクトリからの自動取込みはありません。[科学記録の形式](../docs/registry_data_guide.md#snapshotの入力例)・[取得と照合の手順](../docs/data_sources.md)

この作業領域はwheel・ソース配布物の収録範囲外です。原資料を引き渡す場合の出典と利用条件は、該当する記録から確認します。[研究用Registryの出典](../registry/SOURCES.md)・[配布範囲](../docs/source_license_policy.md#現行版の配布範囲)
