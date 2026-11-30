# データ取得・照合・保存

取得した物性値や反応データを利用するには、原資料が指す対象と量を確かめ、目的の状態や反応に対応づけます。この文書は、手元の原本や外部資料を解析で読める記録にし、同じ原本を追跡できる形で保持する手順を説明します。各入力欄の意味は[科学記録の形式](registry_data_guide.md)、利用条件と出典は[収録データと配布条件](source_license_policy.md)を参照してください。

## 操作の選び方

| 手元にあるもの・行いたい作業 | 操作 | 次に確認するもの |
|---|---|---|
| 対応する公開データまたはローカル原本を共通形式にする | `acquire` の取得先コマンド | `snapshot.yaml`、原本、`attempts.yaml` |
| 対象が同定されたsnapshot、照合済みoverlay、Registryを読み直す | `rgen analyze --evidence PATH` または設定実行の `evidence` | 解析結果に保存された対象・量・適用条件・採否 |
| 外部名やチャネルの対応が確認できていない | `rgen ingest SNAPSHOT --result RESULT --out CASE` | `overlay.yaml` と `review_queue.yaml` |
| 照合済みの記録を次回もRegistryから利用する | `rgen adopt INPUT --registry DIRECTORY` | 書込み件数、保留、登録先と参照原本 |
| Registry内の記録形式と元素・電荷収支を点検する | `rgen check --registry DIRECTORY` | 形式エラーや収支の不整合 |

取得結果の型検証、既存候補への照合、科学的な審査、永続保存にはそれぞれ別の結論があります。例えば、`imported` の断面積は、反応枝に対応づけて保存した後も `imported` です。用途での利用には、対象、量の定義、条件、審査範囲を確認します。snapshotは参照専用を既定とし、探索候補を導入する宣言は入力形式の `candidate_scope` で区別します。[出典と資格](registry_data_guide.md#出典と資格) · [候補の定義](registry_data_guide.md#対象と反応)

`--evidence` はRegistryディレクトリ、snapshot、overlayを繰り返し指定できます。明示パスの欠落や形式不正は入力エラーです。出典間の値選択には量・対象ごとの `data_selection` を使います。断面積・速度論資料は保存された反応への後段の照合として扱います。物理判断の根拠に採る場合は、新しい解析入力に明示します。[数値の採用要求](output_reference.md#数値の採用要求) · [設定実行の入出力](output_reference.md#設定実行と必要量の照会)

## 出典と原宣言の管理

### 取得先と結果の確認

`acquire sources` で取得方法、対応する量、一括導入の区別、出典の確認先を調べられます。取得先台帳を参照する操作です。共通形式の手元の記録は、独自のprovider名を付けて直接読み込めます。[取得先台帳](../src/acquire/source_catalog.yaml)

`acquire` の取得先コマンドは新規または空の出力先へ実行します。`attempts.yaml` に完全要求と結果があり、成功した記録の原宣言をsnapshotに保持します。取得の再試行は新しい出力先へ行い、以前の原本と結果を対応づけられるようにします。終了コード0は `produced` があり `failed` がない場合、1は取得結果は保存されたもののこの条件を満たさない場合、2は入力エラーなどで処理できない場合です。0でも一部の要求が資料内で未収録の場合があります。

| 取得結果 | 意味 |
|---|---|
| `produced` | 原資料の宣言、または依頼したファイルを取得しました。値を指定条件で利用できるかは解析時に評価します。 |
| `not_found` | 照会した資料に対応する記録がありませんでした。 |
| `not_supported` | 指定した対象・量はこの取得先の実行範囲外です。 |
| `identity_unresolved` | 資料の対象・参照を依頼した物理対象へ一意に照合できませんでした。 |
| `failed` | 通信、原応答の形式、依存関係などに取得または変換の失敗がありました。 |

PubChemの `identity` はcompound/CIDを得た結果です。解析で使う構造を示す `structure_identity` は、明示したグラフ記録を対象とする別の要求です。[取得要求の対象と検索名](#取得要求の対象と検索名)

### ファイル取得とローカル変換

台帳の直接ファイルURLを取得するときは `acquire fetch SOURCE_ID --catalog CATALOG.yaml --out WORK` を使います。台帳の `file` に明示したHTTPS URLが対象です。`endpoint` の案内ページだけを持つ項目はファイル取得の対象外です。標準台帳を用いる場合は `--catalog` を省略できます。

取得したバイト列は `original.bin` に、取得時刻・要求URL・最終URL・SHA-256・台帳に宣言された形式や版は `acquisition.yaml` に保存されます。形式の確認は対応形式らしい応答が得られたかを調べるために使います。科学量へ変換するには `original.bin` を該当するローカル変換コマンドへ明示して渡します。[取得の実装](../src/acquire/download.py)

変換時に隣接する `acquisition.yaml` のファイル名とSHA-256が一致すれば、`acquisition.source_manifest` として原出典を引き継ぎます。同名ファイルのハッシュ不一致、不正形式、重複した欄は書込み前にエラーになります。変換先の原本パスは上流manifestのパスと区別します。WebBookなどで複数ページを扱う場合も、各対象の原ページ・検索条件・ハッシュをその記録に対応させます。[記録の出典と原本参照](registry_data_guide.md#出典と資格)

変換に使ったバイト列を `raw/` へ保存し、原本・数表を用意してからsnapshotを公開します。解析は記録に書かれたパスとハッシュを辿ります。移設時は元の宣言と検証済みの内容参照を保持します。

### 設定実行と取得失敗

設定実行のproviderは有効な完全要求について取得を準備します。対応範囲外は `run.yaml` の準備結果に保持します。ローカルページを使う場合は、本文、対応する取得manifestと参照HTTP原本の内容を準備時に束縛します。実行時に同じ内容を確認し、そのバイト列で変換します。準備後に内容を変更した場合は再準備が必要です。種入力はそのジョブで照会する要素だけを使います。[設定実行と必要量の照会](output_reference.md#設定実行と必要量の照会)

NASA YAML・CHEMKIN・ExoMolの一括導入は独立操作で行い、できたsnapshotを解析入力として指定します。通常のproviderを `always` にした場合も、実行するのは対応する完全要求です。取得処理と準備はCLIと設定実行で共有し、原資料の語彙を解釈するadapterは取得先ごとに分かれます。

HTTP取得は取得先に共通の実行境界で有限の再試行・待機・リダイレクト追跡を行い、HTTPSを維持します。404の未収録、通信・HTTP・本文形式の失敗を区別します。補助のPubChem同義語応答が失敗しても、本体応答にある取得済みのCIDなどと失敗の根拠を保ちます。ASDの部分失敗も対象ごとに保持します。`acquisition.http_attempts` とハッシュ付き原本から各応答を確認できます。[通信の実装](../src/acquire/http.py)

## 同定と存在根拠

### 保存済み結果との照合

状態の照合では組成、電荷、相、構造、内部状態を確認します。反応の照合では左右の状態と係数のほか、過程、第三体・安定化、数値が主張するチャネル範囲が必要です。例えば、過程が分からない式は既存の型付き反応へ推測で割り当てず保留します。既存結果に含まれる `reaction_id` だけを明示した記録は、保存対象の物理情報を参照して照合します。状態の存在、構造の同定、物性値、反応の支持は、対応する独立した主張を確認します。[記録の対象と反応](registry_data_guide.md#対象と反応)

```powershell
rgen ingest SNAPSHOT.yaml --result RESULT --out work/case-review
```

`RESULT` は現行形式の結果です。照合済みの記録は `work/case-review/overlay.yaml`、照合できなかった原記録と理由は同じ案件の `review_queue.yaml` で確認します。正常終了でも保留はありえます。CLIには今回の保留数と案件の保留累計が出ます。

一つの案件には複数のsnapshotを順次照合できます。`review_queue.yaml` の形式2は、`review` に保留した原宣言・出典、`matches` に原入力ごとの最新の対応先を持ちます。snapshotと基準結果を、その回に読み取ったSHA-256で辿れます。基準結果を更新した後に同じ原入力を同じ案件で照合できれば、その保留が解消します。原値や同定を変更した入力は別宣言です。

overlayと保留を一つのwriterが更新し、通常のI/O失敗では変更済みのファイルを復旧します。親ディレクトリの `.<案件名>.ingest.lock` は書込み調整に使われます。案件を移す際は数表等の相対参照先も含めて配置を保ちます。採用した数表をモデル担当者へ渡す用途では設定実行から引き渡せます。[反応セットと科学量の引渡し](output_reference.md#反応セットと科学量の引渡し)

### Registryへの明示保存

`adopt` はoverlayと、物理対象を同定できる共通snapshotを受け付けます。保存先を既存のディレクトリとして用意します。空のRegistryにも保存できます。次は照合した記録について書込み予定を調べる例です。

```powershell
rgen adopt work/case-review/overlay.yaml --registry DIRECTORY --dry-run
```

結果の対象と書込み件数を確認し、保存する場合は同じ指定で `--dry-run` を外します。照合が済んでいるsnapshotは第1引数に直接指定できます。空のsnapshotは保存対象なしとして拒否されます。未配置の対象は `unplaced` に示し、形式不正や同IDの科学内容の競合はエラーと区別します。対応する新規状態・反応には参照専用の保存容器を作り、各記録にある候補範囲と審査資格を維持します。[Registryの容器と科学記録](registry_data_guide.md#更新操作)

`adopt` と設定実行の `persist` は同じ保存境界を使います。実際に書き込む際は一度に一つのwriterがRegistryの読込みから更新までを担当し、二つ目は待機せず拒否されます。親ディレクトリの `.<Registry名>.adopt.lock` はOSの書込み調整に使われます。更新時は原本・数表を一時領域へストリームコピーし、解析・準備に使った原本の期待SHA-256を公開前に検証します。通常のI/O失敗は復旧を試みます。同時読込みや外部からの直接編集、プロセスや電源の中断は保証範囲外です。[保存の責務](core_design.md#データを変更する境界)

## 取得要求の対象と検索名

`chemicals`、`cccbdb`、`pubchem` などは、種名の配列または `states` 配列を持つYAMLを読みます。現行の解析結果を指定する場合は状態一覧の物理入力を使います。`id` は値を求める対象、`query` は取得先で使う検索名です。

```yaml
states:
- id: O2@ground
  phase: gas
  query: oxygen
- id: CO2@ground
  phase: gas
```

組成・電荷・相・状態を併記する場合はIDと揃えます。異性体や核種を区別する構造は `structure` を指定します。検索名は、明示した `query`、対象の構造識別子、IDの化学式部の順に選びます。取得時の検索名と原対象は `source_declaration.acquisition.request` の `query/target/written_target` に保持し、取得元の組成・構造識別子・名称は `source_identity` へ記録します。CCCBDBのように同組成に複数の構造や状態がある資料では原名を明示して該当対象を選びます。

特定構造の値は、取得元が示す構造を持つ記録に置きます。グラフを同値と確認できた場合はその構造で解析対象と照合できます。取得先が別の識別体系を使うときは、同じ物理対象を指す出典が必要です。構造の比較が成立しない場合は物性と構造の宣言を分け、構造は保留とします。InChIの核種や立体を返却SMILESが表さない場合も原本を保持して同定を保留します。`identified_target` に要求から精密化された対象を記録する場合があります。[状態と物性](registry_data_guide.md#状態と物性) · [PubChem PUG REST](https://pubchem.ncbi.nlm.nih.gov/pcfe/docs/pug-rest.html)

`chemicals` と `cccbdb` の単純な化学式入力は、中性・気相・基底状態の依頼です。未対応の相や内部状態を明示した場合は取得範囲外になります。NASA YAMLは別に気相イオン等にも対応します。PubChemは、物理対象の同定が残るnative別名から取得したCIDを `identity.yaml` に `identity_only` として保持できます。照合できた完全SMILESの記録には `review_scope: [structure_identity]` が付き、質量の取得と区別できます。例えば `[{id: SF5, query: '10546-01-7'}]` は検索名と対象を分ける入力例です。

## 用途別の取得元と参照

必要な対象・量・参照条件を先に定めます。適格な直接値がある場合はその値を使い、別出典で補う場合は量に依存する参照基底、相、構造、電荷、核種、温度、圧力を揃えます。[量ごとに必要な情報](registry_data_guide.md#量ごとに必要な情報) · [反応別の判定根拠](reaction_judgment_matrix.md)

| 必要な量 | 参照資料と入口 |
|---|---|
| 形成量・IE・EA | WebBookの対応する表は変換できます。ATcTの0 K／298.15 K生成量は版と対象を確認して共通記録に記入します。[ATcT v1.228](https://atct.anl.gov/Thermochemical%20Data/version%201.228/index.php) · [WebBookの量定義](https://webbook.nist.gov/chemistry/ion/) |
| 解離エネルギーD₀ | 原著が指定する親とフラグメントへの0 K差を[反応エネルギーの記入形式](registry_data_guide.md#科学量の定義と反応エネルギー)で記録します。COの分光定数表の記号 `D_e` は遠心歪定数です。[D₂の原著](https://doi.org/10.1063/1.3374426) · [HDの原著](https://doi.org/10.1063/1.3483462) · [COの分光定数](https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=1000) |
| PA・GB | 共役対、温度、GBの標準圧を確認して独立したPropertyへ記入します。現行のWebBook変換はHf・IE・EAを対象とします。[WebBookのNH₃データ](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7664417&Mask=20) |
| 原子・分子の準位 | 原子はASDの電荷段階・基底ゼロ・個別行、分子は原著の直接差または同じ同位体・版のExoMol準位表を使います。電荷段階をまたぐ差には対応するIEを使います。[ASD](https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) · [ExoMolの形式原著](https://exomol.com/static/papers/548.pdf) |
| 熱関数 | 資料が宣言する温度域・標準圧と元素参照を確認します。ローカルNASA7を変換でき、CCCBDBの現行取得対象は分極率です。[JANAFのNH₃表](https://janaf.nist.gov/tables/H-083.html) · [CCCBDBの熱関数](https://cccbdb.nist.gov/thermox.asp) · [元素参照](https://cccbdb.nist.gov/refstatex.asp) · [NASA7の係数規則](https://cantera.org/3.2/reference/thermo/species-thermo.html) |
| 構造・質量 | 原資料の構造と対象を照合します。質量は自然組成の標準原子量、明示核種の質量、組成和、イオンの値を使い分けます。[PubChem](https://pubchem.ncbi.nlm.nih.gov/pcfe/docs/pug-rest.html) · [標準原子量](https://ciaaw.org/atomic-weights.htm) · [個別核種の質量](https://ciaaw.org/atomic-masses.htm) |

断面積・速度論DBの固有形式を変換するadapterは現行パッケージの範囲外です。共通形式で対象・量・条件を記録した資料は、後段の照合に使えます。数表の受入、用途別の係数利用、分布による積分はそれぞれ別の情報を使います。[数値記録の入力形式](registry_data_guide.md#反応とdataset) · [判定と数値利用](output_reference.md#判定と数値利用)

## 取得adapterの範囲

### NIST WebBook

```powershell
acquire webbook SPECIES.yaml --out work/webbook
acquire webbook SPECIES.yaml --page PAGE.html --out work/webbook-local
```

例えば `[{id: N2, query: C7727379}]` を種入力に使います。保存ページからの変換は一対象ずつです。中性・気相・基底対象についてHf・IE・EAを変換し、値・単位・不確かさ・方法・注記・参考文献と元HTMLを保持します。Shomate熱関数や出現エネルギーは対応するHf・IE表とは区別します。個別のIE/EA測定行で原資料の状態確認が必要なものは `source_state_unconfirmed` を保持します。垂直・断熱の宣言は定義として残します。

明示した構造は元のInChI、物質名、掲載別名に照合し、多原子分子の出典構造を化学式だけの対象へ転記するには同一性の根拠を要します。形成量の参照温度・圧力は原資料の宣言を引き継ぎます。CAS/URIは物質への参照です。測定行の公式IDがない場合は科学内容から行を識別し、生成の規則を原宣言に残します。[WebBook公式説明](https://webbook.nist.gov/chemistry/guide/)

### 熱力学原本の導入

```powershell
acquire nasa SPECIES.yaml --file THERMO.yaml --source-phase gas --standard-pressure-pa 100000 --out work/thermo
acquire chemkin THERMO.dat --standard-pressure-pa 100000 --out work/chemkin
```

上の標準圧は、原資料で1 barを確認したときの指定例です。NASA YAMLは各 `thermo.reference-pressure`、原本全体の `reference-pressure`、または対応する明示圧を使います。原本全体の圧力と明示入力が矛盾する場合は拒否します。相は各種や原本全体の宣言を確認します。未記載の相を原資料で確認できるときは `--source-phase` で指定します。Cantera実行環境は導入先の要件ではありません。

NASA YAMLでは原名が種・状態の文法で読めるときは、組成、電荷、相、構造、内部状態の明示欄と一致することを確認します。`AR` や `Ar(+)` など確認済みの表記は共通対象へ対応します。明示された励起・振動・回転状態は別の対象で、`query` は原名を選ぶために使います。明示SMILESは組成・電荷・核種とグラフ同値性を検証します。

型・形式の不正は入力エラーです。不一致が確認された対象は `not_supported`、構造照合に必要な情報が揃わない場合や適格候補が複数ある場合は `identity_unresolved` です。原資料の内部欄が互いに矛盾する場合は該当行を採らず、他に適用できる行があれば取得に使えます。非採用の宣言と理由も取得情報に残します。取り込んだNASA7は `imported` の参照記録です。

CHEMKINでは45列目のG/L/Sを相として保持し、種ごとの中間温度欄が空白ならTHERMOの共通温度行を参照します。原資料で未確認の標準圧は未確定として保持します。現行の熱モデルはNASA7が対象で、NASA9やShomateは別形式です。[NASA7の記入事項](registry_data_guide.md#量ごとに必要な情報) · [CHEMKINの公式形式](https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/chemkin_in/ckin_therm_sec_defaut.html)

### 原子準位・熱化学・物性

#### ASDの掲載準位

元TSV、query URL、SHA-256、準位ごとの注記・不確かさ・参考文献を保存します。半経験・計算由来を示す括弧と、疑義や未知基準を示す `?`、dagger、`+x` 等を区別します。絶対基準を確定できる掲載準位から概要を作り、Jが不明なE1候補は保留します。

| 概要量 | 掲載集合で集計するもの |
|---|---|
| `lowest_excitation_energy_eV` | ground termからの正の最小励起。ground termの微細構造はこの概要から分けます。 |
| `no_lower_e1_candidate_energy_eV` | 厳密に低いエネルギーにパリティ・J条件を満たす下位候補がない準位の最小値。 |
| `ground_e1_candidate_energy_eV` | ground準位とのパリティ・J条件を満たす正の最小励起。 |

これらのE1条件は掲載集合と選択則の一部に基づきます。個別状態の帰属、行列要素・強度・寿命・衝突消光・人口には別の情報が必要です。[ASD準位と注記の説明](https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) · [ASDの遷移候補](https://physics.nist.gov/PhysRefData/ASD/Html/lineshelp.html)

```powershell
acquire asd Ar C+ --resolved-below 12 --out work/asd
acquire asd Ar --assign 'Ar@1s5' 018001.000002 --out work/ar-1s5
```

`--resolved-below` は、確定したJ・一意の準位名・同電荷の基底ゼロ・対応する電離限界を確認できた正の絶対準位のうち、指定上限以下かつ電離限界未満の準位を取り込みます。ASDの既定Hは¹Hを指すため、同位体未指定のHへの実準位の割当ては保留します。`--assign` ではLevels Formで行IDを表示して配位・項・Jを確かめ、既存の状態名と一行を対応づけます。両経路の個別 `excitation_energy_eV` 記録は参照基底を `related_state` に持ち、`imported` として保存されます。[ASD Levels Form](https://physics.nist.gov/PhysRefData/ASD/levels_form.html)

#### ExoMolの分子準位

同一同位体・同一データセットの公式 `.def.json` と `.states` または `.states.bz2` を使います。閉殻二原子分子の `dcs` と、電子状態・角運動量成分が列定義にある二原子分子の `dos` が対応範囲です。RDKitで明示SMILESと定義の核種を照合します。`--rows` は元データセット内の準位IDです。

```powershell
acquire exomol 1H2__RACPPK.def.json 1H2__RACPPK.states.bz2 --ground 'H2@ground;structure=smiles:[1H][1H]' --ground-row 1 --rows 2 --out work/exomol
acquire exomol 16O2__SWYT.def.json 16O2__SWYT.states.bz2 --ground 'O2@ground;structure=smiles:[16O]=[16O]' --ground-row 1 --rows 10 104 116 --out work/o2-swyt
acquire exomol 14N-16O__XABC.def.json 14N-16O__XABC.states.bz2 --ground 'NO@ground;structure=smiles:[14N]=[16O]' --ground-row 1 --rows 32 172 332 --out work/no-xabc
```

参照行は `dcs` では一意な `E=0, v=0, J=0`、`dos` では全表で一意な `E=0, v=0` です。`dos` ではNOの `J=1/2` のような基底も使います。必要な電子項、振動、J、パリティ、結合方式に応じた追加量子数と、MARVEL・有効ハミルトニアン・計算等の由来を保存します。`gtot` は核スピン重みを含む元の縮退度です。読込みでは選択行、参照行、データセット版、ファイルのSHA-256と行数を保持します。`dos` の行数不一致や同じ量子数の競合は取込みエラーです。

状態別反応の下位端点に基底を使う場合は、recordの `related_state` にある完備な基底IDを指定します。元の `--ground` は `source_declaration.ground.requested_state` へ保存されます。振動・回転・電子の単一軸を分け、複数軸が変わる場合や軸が確定しない場合は `rovibronic` とします。純粋な緩和過程への適用は両端の量子数から別途判定します。出力は未審査の参照記録です。[緩和過程の判定](reaction_judgment_matrix.md) · [ExoMolの量子数](https://www.exomol.com/data/quantum-cases/) · [¹H₂ RACPPK](https://exomol.com/data/data-types/linelist/H2/1H2/RACPPK/) · [¹⁶O₂ SWYT](https://www.exomol.com/data/molecules/O2/16O2/SWYT/) · [¹⁴N¹⁶O XABC](https://www.exomol.com/data/molecules/NO/14N-16O/XABC/)

#### ローカルデータベースとCCCBDB

`acquire atoms ELEMENT --out WORK` は任意依存のmendeleevから原子の物性を取得します。EAのCLI表示は有限な名目EAの符号です。電子束縛の判定で使う量と不確かさ、付着の安定化や速度は個別に確認します。

`acquire chemicals SPECIES.yaml --out WORK` は輸送物性と熱化学を同じ対象同定から取得します。設定実行では要求量に対応する表を照会し、方法・単位・参照条件は量ごとに保持します。取得元の化学式を照合し、例えばCFをCH₃Fの別名として扱いません。形成量などでは選んだHfg/S0gの表名、パッケージ版、CAS、量の原IDを保持します。出典で確認したATCT_G/CRCの参照温度は298.15 Kです。未知の標準圧や電子規約は未確認として残します。

`acquire cccbdb SPECIES.yaml --page PAGE.html --out WORK` は中性気相基底対象の分極率を、対応するローカルHTMLから取得します。明示照会で取得する場合は `--page` を省略できます。元の物性資料・方法は確認できる範囲で記録します。[取得先台帳](../src/acquire/source_catalog.yaml)

## 派生量の作成

`rgen derive --registry DIRECTORY --out derived.yaml` は、適格な親状態または原子の質量と、親の0 K形成量・個別準位差を使って、対応する派生量を一つのoverlayに保存します。質量の条件と形成量の条件は独立です。組成和では結合による質量欠損を、励起準位への対応では `E/c²` を無視する近似を記録します。自然組成の原子量と明示核種の質量は別の入力です。原子・親・準位の入力記録と参照条件を原宣言に保持します。[形成エンタルピーの参照](registry_data_guide.md#形成エンタルピーの参照)

出力は検証した一時ファイルから指定先へ置き換えます。既存資料と派生量を併用する場合は、解析時にそれぞれを `--evidence` に指定します。派生の対象は質量と解像準位の0 K形成量です。有限温度熱補正には独立した物理量と方法が必要です。[独立した気相計算](computation_design.md)
