# 図0　plasma-reactgen の全体像

[印刷用PDF](00_overview.pdf) · [編集用SVG](00_overview.svg) · [600 dpi PNG](00_overview.png) · [PowerPoint](00_overview.pptx) · [全図の一覧](../README.md)

![Feed and candidate generation at the top; eight assessment layers in the centre, crossed by five candidate strands that carry pass, fail, unknown or not-applicable marks; evidence sources on the left and Psi4 operations on the right of each layer; a selection funnel leading to delivery.yaml and the receiving model, with every candidate saved in result/.](00_overview.svg)

中央の帯が判定レイヤーです。上から既定の実行順に並び、点線の3段は `assessments` に追加する任意段です。縦の線は候補の反応を表し、どのレイヤーもすべての候補に結論を付けます。左は各レイヤーが読む資料、右は値を補えるPsi4の計算です。最後の選定を通った反応だけが `delivery.yaml` に入り、採用しなかった候補も理由とともに `result/` に残ります。線と結論の印は模式図です。

| 判定レイヤー | 決めること | 読む資料 | 補える計算 |
|---|---|---|---|
| Balance & form（常時） | 元素・電荷・明示核種の収支と、過程が宣言する粒子の役割 | 候補自身の組成と電荷 | ― |
| State | 参加状態の同定、存在支持、基底陰イオンの電子束縛 | Registry・snapshotの状態記録、PubChem（分子構造）、NIST ASD（原子の電子項・準位） | `endpoints`（電子親和力） |
| Thermochemistry | 共通参照の反応ΔHと、指定温度・標準圧でのΔH°・ΔG° | Registryの生成エンタルピーとNASA7、変換したNASA7・CHEMKIN、WebBookとchemicalsの生成エンタルピー | `thermal`（RRHO）、`endpoints`（生成エンタルピー） |
| Intrinsic energy | 0 K端点差と出口条件の両立、しきい値とIE・EAの関係 | Registryの準位とIE、NIST ASD（準位）、WebBookとmendeleev（IE・EA）、ExoMol（二原子分子の準位） | `endpoints`（ΔE・IE・EA）、`electronic`・`levels`（励起エネルギー） |
| Reaction evidence | そのチャネルを直接支持する資料の有無 | 読み込んだ反応記録 | ― |
| Collision（任意） | 指定した入射エネルギー・座標系での必要条件 | 粒子の質量と、設定した入射条件 | ― |
| Cross section（任意） | そのチャネルで断面積を使えるか | 読み込んだ断面積データ | ― |
| Rate coefficient（任意） | モデルで速度係数を使えるか | 読み込んだ速度係数データ | ― |

実線の枠のタグは `data.initial` で読む手元の資料です。破線の枠のオンラインDB・ライブラリとPsi4の計算は、`data.operations` や段内の `methods` で指定したときだけ実行します。選定では、既定で保存則・式整合・状態の同定・存在支持の成立を求め、固有エネルギー収支が反証された枝を除きます。`delivery` で求めた判定・量を加えたうえで、供給から全反応物に到達できる反応を選びます。[判定レイヤー別の入力](../../input_reference.md#判定レイヤー別の入力)・[取得先と対応量](../../data_sources.md)・[気相計算](../../computation_design.md)

この図に描いていない入口もあります。NIST CCCBDBの分極率はDNT向けの衝突対物性に使います。`barrier` は指定経路の障壁を要求したときに計算します。不足した資料は `acquire`・`rgen ingest`・`rgen adopt` で用意し、次の実行で `data.initial` に指定します。

> **Figure 0. Overview of plasma-reactgen.** Candidate channels generated from the feed pass through the assessment layers, and each layer records pass, fail, unknown or not applicable for every candidate. Local records (Registry, snapshot) are always read; online databases, libraries and Psi4 operations run only when configured. The selection keeps the channels that meet the required verdicts and quantities and are reachable from the feed. Every candidate remains in `result/`. Strands and verdict marks are schematic.

作図は [overview.py](../source/overview.py) で行います。リポジトリのルートで `python docs/figures/source/overview.py` を実行すると、3形式を同じ内容で再生成します。文字はArial（ない環境ではHelvetica、Liberation Sans、DejaVu Sansの順）で描き、PDFには使用した文字だけを埋め込みます。

[PowerPoint版](00_overview.pptx)は16:9の3枚です。1枚目は全体図、2枚目は判定レイヤーと資料・計算の拡大、3枚目は供給からモデルまでの流れです。文字はテキスト、アイコンやタグは図形のグループなので、PowerPointで文言・色・配置を編集できます。各部品には選択ウィンドウで探せる名前を付けています。生成には [overview_pptx.py](../source/overview_pptx.py) を使い、python-pptxとPillowが必要です。判定レイヤーの名称・責務・資料・計算・結論の印は [overview_content.py](../source/overview_content.py) にあり、図とスライドの両方がこれを読みます。
