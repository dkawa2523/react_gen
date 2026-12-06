plasma-reactgen

ガスと供給粒子からプラズマ反応の候補を生成し、判定根拠と利用できる物理量を反応セットに添えて渡すPythonパッケージです。入力を用意する人は探索範囲と必要量を指定し、受領する人は保存された反応・値・条件・出典を確認できます。

ソース配布物で一つの反応を引き渡す

Python 3.11以上を使い、配布物を展開したディレクトリで次を実行します。同梱の例には電子・基底Arの弾性散乱に必要な状態資料が入っています。この設定はHTMLの図も作るため、Node.js 18以上をPATHに置いてください。出力先には新しいディレクトリか空のディレクトリを指定します。

    python -m pip install .
    rgen check --config cases/elastic/config.yaml
    rgen run --config cases/elastic/config.yaml --out elastic_result
    rgen needs elastic_result --format text
    rgen export elastic_result --out elastic_handoff

採用した反応は elastic_result/delivered/reactions.csv、判定を閲覧するHTMLは elastic_result/figures/index.html にあります。この例で要求する量は、生成物から反応物を引いた0 Kの参照端点差です。同じ状態を保つ弾性散乱なので、全内部エネルギー差も0 eVです。受領者は elastic_handoff/delivery.yaml で 0 eV と対象・条件・根拠を確認できます。

自分の供給・資料を使う

wheelをインストールした環境でも、rgen（解析・引渡し）、acquire（資料取得）、rgen-compute（独立した物性計算）の各コマンドを利用できます。供給から候補を調べる入口は次のとおりです。

    rgen analyze Ar --supply e --out ar_candidates

この指定は手元の資料を読み込む前の候補探索です。状態や物性の根拠を追加する場合は、用意したRegistryディレクトリ、snapshotまたはoverlayを --evidence PATH で指定します。判定段と順序、計算、引渡しに必要な量を選ぶ場合は自分の設定ファイルを使います。

    rgen check --config my_case.yaml
    rgen run --config my_case.yaml --out my_run
    rgen needs my_run --format text
    rgen export my_run --out my_handoff

ソース配布物の docs/input_reference.md が設定、docs/output_reference.md が結果と受領形式の仕様です。資料の取得・照合は docs/data_sources.md、記入形式は docs/registry_data_guide.md、熱化学などの独立計算は docs/computation_design.md にあります。研究用Registryや過去の解析結果は別途管理する資料です。以前の保存形式の実行を再利用する場合は、元の設定・資料から新しい出力先に実行してください。
