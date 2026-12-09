# 同梱ケースとAr⁺供給ケースのベンチマーク（2026年11月11日）

2026年11月11日のコミット `4ad4457` で公開し、`db5f644` で文書から外した結果一式を、当時のファイルのまま収録した。生成器1.0.0、正規結果のschema 5で作成しており、現行版の `rgen` と `export.read` では読み込めない（形式不一致で終了コード2）。数値と判定は当時の実装とRegistryに対するもので、現行の判定には使わない。

調べたのは、同梱4ケースの候補数・判定の内訳・実行時間と、Ar⁺を明示供給したときのDNT向け粒子対とチャネルである。文献の反応リストとの照合は行っていない。照合は[2026年12月6日の文献ベンチマーク](../2026-12-06_collision_channels/README.md)を参照する。

| 条件 | 内容 |
|---|---|
| 実行 | `python -m reactgen.cli analyze --input <case> --evidence registry --out <directory>`。Windows 11、Python 3.12.8、RDKit 2024.09.6 |
| 資料 | 当時のGit収録Registry（指紋 `f23e08097518a9a00255fbe13faa3cfee248c03859ac7ddb1e3852f3d0a62b4b`） |
| Ar⁺供給ケース | Ar、Ar/O₂、Ar/SF₆/O₂は元の供給にAr⁺を追加し、名前に `_ion` を付けた。Ar/CF₄は2点のAr⁺衝突エネルギーを指定した別入力。入力は `*_ion.yaml` |
| 測定値とハッシュ | [current.json](current.json)、ケース比較は [summary.csv](summary.csv) |

以下は当時の公開文書（`docs/reaction_judgment_matrix.md` の「ベンチマークとDNT向け出力」）の本文で、リンクだけをこのフォルダに合わせた。

## ベンチマークとDNT向け出力

現行の同梱4ケースを `analyze` で実行し、正規YAMLの再読込みと補助CSVの照合を行った。全ケースで `max_depth=1` に達し、終了コード1と部分探索の結果を保存した。以下の反応数は候補数で、資料支持やエネルギーの各判定は独立して集計している。指定条件で採用できる速度係数は4ケースとも0件だった。[ケース比較CSV](summary.csv)・[測定値とハッシュ](current.json)

| 標準入力 | 状態 | 反応候補 | エネルギー判定 成立／不成立／未確定／適用外 | 資料支持あり | 結果ZIP |
|---|---:|---:|---:|---:|---|
| Ar | 12 | 49 | 7／0／4／38 | 3 | [Ar](results/ar.zip) |
| Ar/CF₄ | 66 | 373 | 11／23／211／128 | 11 | [Ar/CF₄](results/ar_cf4.zip) |
| Ar/O₂ | 31 | 208 | 12／12／18／166 | 10 | [Ar/O₂](results/ar_o2.zip) |
| Ar/SF₆/O₂ | 127 | 933 | 13／12／566／342 | 28 | [Ar/SF₆/O₂](results/ar_sf6_o2.zip) |

各ZIPを展開すると、再現入力 `case.yaml`、元の `result.yaml`、反応・状態の一覧、判定別CSV、Registryの帰属記録を開ける。

### ベンチマークの比較図

![標準4ケースのエネルギー判定を成立・不成立・未確定・適用外に分けた比較図](figures/energy_verdicts.png)

| 図 | 比較する量 |
|---|---|
| [標準ケースの実行時間](figures/cli_wall_time.png) | CLIの起動から結果保存までの実測時間。各ケース1回。 |
| [正規YAMLの読込み時間](figures/yaml_read_time.png) | 2種類のパーサーについて、構文解析と正規結果の検証にかかった時間を分けて表示。 |
| [DNT候補と文献支持](figures/dnt_evidence.png) | Ar⁺を供給した補足4ケースの候補数と、そのうち資料支持がある件数。 |

### 標準ケースの反応と経路の図

エネルギー余裕図は、指定衝突対で重心系エネルギーと端点差の両方が得られた枝を表示する。代表経路図の `--checked` は保存された必要条件を確認した経路、`conditioned` は必要条件が未確定の枝を含めて確認できる候補経路を示す。

| ケース | 重心系エネルギー余裕 | 代表経路 |
|---|---|---|
| Ar | [e＋Ar](figures/cases/ar/energy-Ar-ground-e-fd698760.svg) | [Ar⁺（`--checked`）](figures/cases/ar/pathway.png) |
| Ar/CF₄ | e＋CF₄ [1ページ目](figures/cases/ar_cf4/energy-CF4-ground-e-99a47f80-001.svg)・[2ページ目](figures/cases/ar_cf4/energy-CF4-ground-e-99a47f80-002.svg) | [CF₃（`conditioned`）](figures/cases/ar_cf4/pathway.png) |
| Ar/O₂ | [e＋O₂](figures/cases/ar_o2/energy-O2-ground-e-757e9680.svg) | [O（`--checked`）](figures/cases/ar_o2/pathway.png) |
| Ar/SF₆/O₂ | [e＋SF₆](figures/cases/ar_sf6_o2/energy-SF6-ground-e-f2e7bf1c.svg)・[e＋O₂](figures/cases/ar_o2/energy-O2-ground-e-757e9680.svg) | [SF₅（`conditioned`）](figures/cases/ar_sf6_o2/pathway.png) |

### DNT補足ケースの結果

標準入力の初期供給にイオンがないため、深さ1ではDNT向けの入口が生じない。補足4ケースではAr⁺を明示供給した。Ar/CF₄のみ、Ar⁺–Arの重心系1 eVとAr⁺–CF₄の重心系20 eVを比較用に指定した。ほかの補足ケースは元の衝突条件を保持する。

| 補足ケース | DNT向け粒子対 | 候補チャネル | 全結果ZIP | 粒子対CSV | チャネルCSV | DNT向けYAML |
|---|---:|---:|---|---|---|---|
| Ar + Ar⁺ | 1 | 48 | [全結果](results/ar_ion.zip) | [粒子対](dnt/ar_ion_pairs.csv) | [チャネル](dnt/ar_ion_channels.csv) | [出力](dnt/ar_ion.yaml) |
| Ar/CF₄ + Ar⁺ | 2 | 283 | [全結果](results/ar_cf4_ion.zip) | [粒子対](dnt/ar_cf4_ion_pairs.csv) | [チャネル](dnt/ar_cf4_ion_channels.csv) | [出力](dnt/ar_cf4_ion.yaml) |
| Ar/O₂ + Ar⁺ | 2 | 168 | [全結果](results/ar_o2_ion.zip) | [粒子対](dnt/ar_o2_ion_pairs.csv) | [チャネル](dnt/ar_o2_ion_channels.csv) | [出力](dnt/ar_o2_ion.yaml) |
| Ar/SF₆/O₂ + Ar⁺ | 3 | 488 | [全結果](results/ar_sf6_o2_ion.zip) | [粒子対](dnt/ar_sf6_o2_ion_pairs.csv) | [チャネル](dnt/ar_sf6_o2_ion_channels.csv) | [出力](dnt/ar_sf6_o2_ion.yaml) |

粒子対CSVで中性粒子の物性値と宣言状況を確認し、チャネルCSVを同じ粒子対で絞ると、反応式と各判定を比較できる。例えばAr/SF₆/O₂の表で `reaction_evidence_verdict` を `pass` に絞ると、資料支持がある枝を特定できる。物性の出典と計算入力の詳細はYAMLにある。

イオンの衝突エネルギーを指定したAr/CF₄補足ケースは、衝突対ごとにエネルギー余裕を確認できる。[Ar⁺＋Ar（重心系1 eV）](figures/cases/ar_cf4_ion/energy-Ar-ground-Ar-ground-2afae54c-selection-38cc3865.svg)・[Ar⁺＋CF₄（重心系20 eV）](figures/cases/ar_cf4_ion/energy-Ar-ground-CF4-ground-95330a7a-selection-38cc3865.svg)

たとえば Ar⁺ + CF₄ の出力では、分極率2.824 Å³、永久双極子0 D、換算質量約27.476 amuを確認できる。衝突半径2.35 Åは工学的な初期値として出典を保持した。輸送フィット用の別の分極率はこの値と入れ替えていない。Ar⁺ + SF₆ → Ar + F + SF₅⁺ は保存結果で資料支持あり、端点差は未確定である。
