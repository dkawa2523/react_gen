# 気相反応の対応範囲と科学的根拠

反応表の一行をモデルに用いる前に、その式と状態・エネルギーについて、どの物理条件が確認できたかを調べます。本書は共通の判定式と適用条件を示し、電子・イオン・中性粒子の各衝突で過程名（`process`）が保証する範囲を整理します。個別の反応を実験が支持するか、速度や断面積が分かるかは、それぞれ対応する資料で確認します。[判定レイヤー別の入力](input_reference.md#判定レイヤー別の入力)

一つの枝を読むときは、まず[共通の判定](#保存則状態対応端点差と衝突条件)を確認し、入射側から[電子衝突](#電子衝突)、[イオン衝突](#イオン衝突)、[中性粒子衝突](#中性粒子衝突)を選びます。イオン・中性粒子の双方に現れる変換には[共通する過程](#イオン衝突と中性粒子衝突に共通する過程)と[結合編集](#イオン中性に共通する結合編集)を併用します。[実行例](#実行例)のArでは、同じ端点資料から入射条件ごとに異なる結論が得られる理由をたどれます。

## 共通の計算・判定と表の読み方

### 保存則、状態対応、端点差と衝突条件

| 判定 | 入力から答える問い |
|---|---|
| 状態整合 | 参加する状態を識別できるか、その状態を支持する資料があるか。基底陰イオンでは電子束縛も独立に調べる。 |
| 保存則・反応式 | 元素、電荷、明示核種の収支、過程が宣言する粒子と状態の役割、準位変化の方向が整合するか。 |
| 熱力学 | 共通の形成量基準で反応エンタルピーを求められるか。温度を指定した場合は、その点で標準反応エンタルピーと標準反応ギブズエネルギーを個別に求められるか。符号で候補を除外しない。 |
| 固有エネルギー | 識別した端点と出口モデルで、収支を満たす非負の入射重心エネルギーがあり得るか。閾値、符号、許容条件を記録する。 |
| 反応資料の支持 | 入出射状態・化学量論・過程と一致する資料が、どの範囲で当該チャネルを支持するか。観測できた断片だけを記載した資料はその主張範囲で使う。 |
| 指定衝突条件（任意） | 単一入射点では、粒子対と座標系を照合し、そのエネルギーが必要条件を満たすかを評価する。熱分布を指定した場合、この点比較は対象外となる。固有閾値や分布に対応する移行係数は各量の結果で確認できる。 |
| 断面積・速度係数（個別に任意） | 対応するチャネル・条件で指定の量を利用できるか。各数値と適用範囲を取得できる。 |

![Arの励起準位の同定、存在の根拠、電子束縛、気相式の元素・電荷の収支と励起方向を独立に確かめる手順](figures/04_state_balance/04_state_balance.svg)

状態整合と保存則・式整合を、電子によるAr(1s₅)の励起で示します。(a) Paschen表記の1s₅はAr Iの励起準位を指し、同定、存在の支持、基底一価陰イオンの電子束縛はそれぞれ別の命題です。不足を補う経路では、設定した取得先だけに照会し、返った記録を対象と用途に照合します。(b) 両辺で量論係数を掛けた元素・電荷・指定核種を比べます。(c) 保存を満たす式でも、電子の役割と準位変化の向きが「励起」の宣言に合うかを別に調べます。

![指定温度の熱化学量を採用する手順と、Ar励起の固有エネルギー許容域を指定点で調べる手順](figures/05_energy/05_energy.svg)

エネルギーに関わる三つの問いは別の判定です。(a) H₂解離の標準反応量は、共通の温度・標準圧で資料（NASA7）と計算（RRHO）の結果を方法別に保持します。ΔᵣH°とΔᵣG°を組で渡す場合は、採用した両成分の基準も照合します。(b) Ar(1s₅)への電子励起の二粒子出口は、しきい値以上の重心エネルギーを許します。この許容域は入射エネルギーを指定せずに判定できます。(c) 同じ枝に重心系の入射点を与えると、必要条件は10 eVで不成立、14 eVで成立します。

![水素の電子衝撃電離について、チャネルの裏付けと断面積の利用可否、速度係数の直接資料と変換の違いを調べる分岐](figures/06_reaction_data/06_reaction_data.svg)

同じ e⁻ + H(1s) → H⁺ + 2 e⁻ を三つの問いで調べます。(a) 状態・量論・過程が一致する審査済みの宣言がチャネルを支持します。(b) 断面積の表は、対象・測定量・単位・適用域を確認したうえで宣言範囲の値を供給します。(c) 速度係数の直接資料は、反応次数・単位・条件を照合します。断面積だけから平均を求めるには、規格化した電子エネルギー分布と別の計算が必要です。断面積はIAEA CollisionDB D108105（Janev・Smith 1993、CC BY 4.0）の表で、cm²をm²に換算しています。

吸熱でも十分な入射エネルギーを持つ二体衝突は運動学的に許容される。例えば基底原子の電子衝突電離の端点差が 15 eV なら、複数粒子出口の固有条件は $E_{\mathrm{COM}}\ge15\,\mathrm{eV}$ である。10 eV と 17 eV では指定衝突条件の判定だけが変わる。一定温度・標準圧の反応ギブズエネルギーは、個々の衝突がこの閾値を越えるかを決めるための量ではない。[電離エネルギーと熱化学の定義](#r8)

反応の符号付き量論係数を $\nu_s=n_{s,\mathrm{out}}-n_{s,\mathrm{in}}$、粒子 $s$ の元素在庫ベクトルを $\mathbf a(s)$、素電荷単位の電荷を $q(s)$ とする。自由電子は $\mathbf a(e)=\mathbf 0$、$q(e)=-1$ と数える。$N_h$ は電子以外の粒子数、$N_e$ は自由電子数。数の対 $(N_h,N_e)_{\mathrm{in}}\to(N_h,N_e)_{\mathrm{out}}$ は量論係数の合計で、$2\mathrm O$ は二粒子として数える。$S$ は量論係数を含む状態の多重集合、$C$ は重粒子の組成ベクトルの多重集合を表す。

$$
\sum_s\nu_s\mathbf a(s)=\mathbf 0,\qquad
\sum_s\nu_s q(s)=0 .
$$

核種ラベルが揃うときは、核種 $(Z,A)$ の個数 $a_{Z,A}(s)$ にも $\sum_s\nu_s a_{Z,A}(s)=0$ を適用する。ラベル不足で照合できない部分と、明示ラベルだけで収支が矛盾する場合は別の結論になる。以下の「状態保持」は組成・相・電荷・構造・内部状態の同じ参加状態を要求する。「準位変更」は核組成・相・構造に対応があり、電荷を保って内部状態が変わることを指す。電荷段を変える際は、核種在庫と比較可能な核配置の対応を調べる。[保存則](../src/reactgen/balance.py)・[参加粒子の判定](../src/reactgen/process.py)

端点差は孤立気相の指定状態について求める。共通の基底参照と電子のゼロを使う場合、$E(s)$ は基底状態のエネルギー $E(s_g)$ とそこからの準位オフセット $\epsilon_s$ に分解できる。基底電荷段の差には、定義と対象の合う断熱値を使う。IEは電離エネルギー、EAは電子親和力、D₀は指定した断片状態への0 Kの解離量を表す。

$$
\begin{aligned}
\Delta E &= \sum_s \nu_s E(s), &
\delta_i &= E(s_{i,\mathrm{out}})-E(s_{i,\mathrm{in}}), \\
E(s)&=E(s_g)+\epsilon_s, &
E(X_g^{q+1})-E(X_g^q)&=IE_q(X)\quad(q\ge0), \\
E(X_g^-)-E(X_g^0)&=-EA(X), &
D_0(P\to F_1+\cdots+F_k)&=\sum_j E(F_j)-E(P).
\end{aligned}
$$

資料の直接端点差と0 Kの共通形成量基準のほか、上式で状態と基準が閉じる組合せを利用する。分解して得る例示式は、対応する生成物や基底準位まで特定できたときの関係である。励起粒子を含む場合、始状態のオフセットは引き、終状態のオフセットは加える。方向を判定する過程では昇降の符号 $d=+1,-1$ に対して $d\,\delta_i>0$ を照合する。差が得られない場合、片方が対応する基底なら基底と励起準位の順序を使い、両方が励起なら方向を未確定にする。[端点差と電荷段の計算](../src/reactgen/energy.py)・[準位方向](../src/reactgen/process.py)・[R8](#r8)・[R9](#r9)

指定された入射・標的と衝突対が対応し、標的が静止する実験室系から換算するとき、入射粒子の質量を $m_p$、標的の質量を $m_t$ とする。孤立二体の名目エネルギー余裕を $M$ と書く。

$$
E_{\mathrm{COM}} = \frac{m_t}{m_p+m_t}E_{\mathrm{lab}},\qquad M=E_{\mathrm{COM}}-\Delta E .
$$

出口が二粒子以上なら $M\ge0$、放射安定化を明示した一生成物なら $M>0$、`isolated` と明示した固定一生成物なら $M=0$ を調べる。浮動小数点上で同値か隣接する入射・端点エネルギーの差は数値計算上のゼロとする。衝突対の不一致、必要量・同定の不足、外部とのエネルギー交換モデルの不足は区別する。入射値を指定しない場合でも、固有エネルギー判定は端点と出口条件から許容される重心系エネルギーの集合を調べられる。例えば、複数粒子出口で ΔE > 0 なら入射は少なくとも ΔE 必要であり、ΔE ≤ 0 なら全ての非負の入射点で必要条件を満たす。固定一生成物で ΔE < 0 なら、孤立系の条件を満たす非負の入射点は存在しない。実際の余裕 M の数値には具体的な入射点が必要である。[公開仕様](output_reference.md#判定と数値利用)

準位差は比較する定義を指定します。0 K参照差は共通参照を持つ項が相殺できます。衝突での全内部差には、固定した準位や、その粒子の内部状態保持を確認した対応と個数を使います。分子の帯起源が確認できても、帰属のない振動・回転は残ります。該当する全内部差、適格な完全準位、または比較できる全成分の範囲を使って必要条件を評価します。[端点差と計算の出力](output_reference.md#計算と経路)

数値資料の役割も区別します。例えば CF₄の電子解離で報告されたCF₃生成の出現値は観測した生成物への資料です。完全な出口状態への支持や、同じ出口を表す0 K端点差には、それぞれ対応する記録を使います。相手と量の定義が適用する限り、反応群の包括的な断面積や係数もその範囲で利用できます。[CF₄分解の一次資料](#r15)

### エネルギー移行係数の物理モデル

孤立した中性二体・非放射の状態間遷移では、保存則から内部エネルギーの減少分が相対並進運動に移ると扱えます。現行の導出は、解像済みの一者が内部状態を変え、相手を保持する枝を対象とします。第三体・表面・外部安定化のない枝で、全内部差 $\Delta E_{\mathrm{internal}}$ をeV、対応する直接の反応係数 $k$ をm³/sで与えると、並進への正味流入係数は

$$
L_T = -\Delta E_{\mathrm{internal}} k
\quad [\mathrm{eV\,m^3/s}] .
$$

導出の範囲は $\Delta E_{\mathrm{internal}}\le 0$ です。方向を指定しない等エネルギーの極限と $k=0$ では0になります。昇降を宣言した過程の成立と、全内部差を使う移行量はそれぞれの条件で確認します。この量は二体の全相対並進に対する係数です。各粒子への配分、粒子人口や温度の発展を評価する用途では、分布・密度と別の収支モデルが必要です。[モデルの実装](../src/reactgen/reaction_quantities.py)・[状態間遷移と振動エネルギーのモデル化](https://pubs.acs.org/doi/10.1021/acs.jpca.2c06042)

二人口間の並進移行は、役割を指定した直接資料を使います。第1人口から第2人口への移行を正方向とし、ビーム・静止標的、または共通平均流速を持つ二つのMaxwell分布の条件と照合します。後者は二つの温度を持ちます。熱分布の条件と保存する定義は、同じ `energy_transfer_coefficient` でも内部から全並進への導出と異なります。[二つの速度分布間のエネルギー移行](https://ntrs.nasa.gov/citations/19660020172)・[定義と保存項目](output_reference.md#エネルギー移行係数)

### 対応表の記号

各表の「式 / 結合 / 準位」は、その過程で確認できる範囲です。「式」は参加する粒子、電子数、化学量論、親・断片・衝突相手の役割を扱います。「結合」は、対応する明示構造で原子・結合・形式電荷・ラジカルの編集を再生できる範囲です。「準位」は、粒子の初終対応と、方向を宣言する枝での準位昇降を扱います。

| 記号 | 実装範囲 |
|:---:|---|
| ○ | 対応する入力・資料で、その過程の項目を評価できます。 |
| △ | 対応する構造編集や適用モデルがある枝など、一部の条件で評価できます。 |
| × | その過程に専用の判定処理がありません。 |
| ― | その過程の判定対象外の項目です。 |

記号は個別結果の判定値とは別です。対象・科学参照、資料の不足や競合、入射対への適用により、同じ過程でも結果は異なります。端点差と重心系の入射条件には上記の共通式を使います。保存する命題と各結果の読み方は[判定と数値利用](output_reference.md#判定と数値利用)を参照してください。

## 電子衝突

非解離過程では重粒子 $X$ の対応を照合し、分裂過程では分割後の断片電荷と出射電子数で分類する。分裂表の $q_P$ は親の電荷、$q_j$ は各断片電荷、$k$ は重粒子出口数。全分裂に整数量論、$N_{e,\mathrm{in}}=1$、重粒子入口一者、$k\ge2$ と $\sum_j q_j=q_P+N_{e,\mathrm{out}}-1$ が共通する。断片を自動列挙する上限と、資料・明示式を判定する式形は区別する。[非解離・分裂の式形](../src/reactgen/process.py)・[分裂の分類](../src/reactgen/chemistry.py)

| 過程 | 反応式の例 | 式 / 結合 / 準位 | 照合する条件とエネルギーの読み方 |
|---|---|:---:|---|
| 弾性散乱 `elastic` | `e + Ar → e + Ar` | ○ / ― / ― | 二粒子で $S_{\mathrm{in}}=S_{\mathrm{out}}$。内部エネルギーは $\Delta E=0$。個々の粒子の運動量移行はこの式から求めない。 [R0](#r0) |
| 非解離電離 `ionization` | `e + Ar → Ar⁺ + 2 e`、`e + Ar⁺ → Ar²⁺ + 2 e` | ○ / ― / ― | $(1,1)\to(1,2)$、$q_{X'}=q_X+1$、$q_X\ge0$。対応基底端点の $\Delta E=IE_q(X)$。基底親から構造を保つ電離に適用できる文献閾値 $T$ があれば、宣言範囲で $T_{\min}\ge IE_{\max}$ は整合、$T_{\max}<IE_{\min}$ は不整合、その他は未確定。浮動小数点の換算境界には許容差を適用する。[閾値比較](../src/reactgen/assessment.py) [R0](#r0)・[R12](#r12) |
| 解離・解離励起 `dissociation` | `e + CF₄ → e + CF₃ + F`、`e + O₂ → e + O(³P) + O(¹D)` | ○ / △ / ― | $N_{e,\mathrm{out}}=1$。中性親なら全断片が中性で、帯電親なら断片電荷の合計を親電荷に保つ。$\Delta E=D_0$ は対応する基底解離端点のとき。励起断片では指定準位を加える。結合切断の照合は対応するグラフ編集がある枝に限る。 [R12](#r12)・[R15](#r15) |
| 励起 `excitation` | `e + Ar → e + Ar(1s5)` | ○ / ― / ○ | $(1,1)\to(1,1)$、同じ電荷段の準位変更で $\delta_1>0$。$\Delta E=\delta_1$ を使う。 [R5](#r5) |
| 脱励起 `deexcitation` | `e + Ar(1s5) → e + Ar` | ○ / ― / ○ | 励起の逆向きで $\delta_1<0$。電子のエネルギー増分を散乱角別に求める処理はない。 [R5](#r5) |
| 解離性付着 `dissociative_attachment` | `e + SF₆ → SF₅⁻ + F` | ○ / × / ― | $N_{e,\mathrm{out}}=0$、$q_P\le0$。中性基底親・中性基底断片から組み立てられる例では $\Delta E=D_0-EA(\mathrm{SF_5})$。負親の枝は、その親と出口に対応した関係を使う。 [R1](#r1)・[R22](#r22) |
| 解離性電離 `dissociative_ionization` | `e + CF₄ → CF₃⁺ + F + 2 e` | ○ / × / ― | $N_{e,\mathrm{out}}=2$、$q_P\ge0$。中性基底親・対応する基底断片の例では $\Delta E=D_0+IE_0(\mathrm{CF_3})$。親の電離閾値だけでは断片を決められない。 [R21](#r21) |
| 共通準位移行 `level_transfer` | `e + SiH₄ → e + SiH₄(ν₄=1)` | ○ / ― / △ | $(1,1)\to(1,1)$、同じ電荷段の準位変更で $\Delta E=\delta_1$。ラベル自体は $\delta_1$ の符号を要求せず、回転・振動・電子の選択則も課さない。 [R1](#r1)・[R12](#r12) |
| 非解離脱離 `detachment` | `e + O⁻ → O + 2 e` | ○ / ― / ― | $(1,1)\to(1,2)$、$q_X<0$ かつ $q_{X'}=q_X+1$。対応する一価アニオン・中性基底なら $\Delta E=EA(\mathrm O)$。 [R1](#r1) |
| 解離性再結合 `dissociative_recombination` | `e + O₂⁺ → O + O` | ○ / × / ― | $N_{e,\mathrm{out}}=0$、$q_P>0$。基底一価親を中性基底親に還元できる例では $\Delta E=D_0(\mathrm{O_2})-IE_0(\mathrm{O_2})$。状態の異なる酸素原子は別出口。 |
| イオン対生成 `ion_pair_formation` | `e + O₂ → e + O⁺ + O⁻` | ○ / △ / ― | $N_{e,\mathrm{out}}=1$、$q_P=0$、少なくとも一つの $q_j\ne0$。電荷保存から正負両方の断片を含む。例の基底端点では $\Delta E=D_0+IE_0(\mathrm O)-EA(\mathrm O)$。 [R1](#r1) |
| 解離性脱離 `dissociative_detachment` | `e + AB⁻ → A + B + 2 e` | ○ / × / ― | $N_{e,\mathrm{out}}=2$、$q_P<0$。基底一価親が中性断片になる形では $\Delta E=D_0(AB)+EA(AB)$。親を保つ非解離脱離とは出口数で区別する。 |
| 非解離付着 `attachment` | `e + O → O⁻` | ○ / ― / ― | $(1,1)\to(1,0)$、$q_X=0$、$q_{X'}=-1$。基底端点の $\Delta E=-EA(\mathrm O)$。束縛の評価に適格な根拠の $EA_{\min}>0$ が支持、$EA_{\max}<0$ または整合する明示的な非束縛宣言が反証。計算値を用いる場合は束縛に関する独立の吟味も必要。競合・境界・欠測は未確定。固定一生成物のエネルギー必要条件も別に返す。[原記録の審査範囲](registry_data_guide.md#出典と資格)・[有限基底と原子の電子親和力についての計算例](https://pubs.acs.org/doi/10.1021/jz1007033)・[R6](#r6)・[R8](#r8) |
| 非解離再結合 `recombination` | `e + Ar⁺ → Ar` | ○ / ― / ― | $(1,1)\to(1,0)$、$q_X>0$、$q_{X'}=q_X-1$。基底端点では $\Delta E=-IE_{q_X-1}(X)$。孤立なら $E_{\rm COM}-\Delta E=0$、放射を明示した場合は $E_{\rm COM}-\Delta E>0$ が必要。第三体交換には別のモデルと条件が必要。 [R6](#r6)・[R8](#r8) |

自動生成する分裂は、親の原子在庫を二つ以上の有限な無順序分割に分け、各断片を中性または一価として割り当てます。親由来の正と負の電荷は各一電荷まで、出射電子は0・1・2です。捕獲により正味中性になる出口が一組の正負断片を含む場合にも、電子と親の条件に従って分裂を分類します。このモデルの範囲を超える電子・電荷割当てでは、保存則の判定とモデルの対応可否を区別します。資料・明示式で対象を対応づけられる非解離の一段電離は、多価の親でも式形を照合します。[電離・分裂の実装](../src/reactgen/process.py)

## イオン衝突と中性粒子衝突に共通する過程

この表は両カテゴリーで同じ判定を使う過程をまとめる。解離系では $P$ を親、$X$ を衝突相手、$F_j$ を断片とする。出口から対応する $X'$ を一粒子引き、残る断片の個数 $n_j$ で $\sum_j n_j\mathbf a(F_j)=\mathbf a(P)$ と相の保持を照合する。編集を伴う枝では対応する構造も照合する。準位変更は、同じ端点の式から衝突相手の始終準位が一意に定まれば、明示式でも計算に使える。二体の群移動・群交換に出る $D,A$ は供与側・受容側、$D',A'$ は対応する出口。$\mathbf g,\mathbf h$ は非空の元素群ベクトルで、電荷を移す場合は元素群と電荷移動量を区別する。[親の分割と群移動の判定](../src/reactgen/process.py)

| 過程 | 反応式の例 | 式 / 結合 / 準位 | 照合する条件とエネルギーの読み方 |
|---|---|:---:|---|
| 弾性散乱 `elastic` | イオン `Ar⁺ + Ar → Ar⁺ + Ar`、中性 `2 Ar → 2 Ar` | ○ / ― / ― | $(2,0)\to(2,0)$、$S_{\mathrm{in}}=S_{\mathrm{out}}$。$\Delta E=0$。運動量移行量は別途評価する。 [R18](#r18)・[R0](#r0) |
| 衝突誘起解離 `collision_induced_dissociation` | イオン `F⁺ + CF₄ → F⁺ + CF₃ + F`、中性 `Ar + O₂ → Ar + 2 O` | ○ / △ / ― | $(2,0)\to(k+1,0)$、$k\ge2$、$X'=X$、$\sum_j q(F_j)=q(P)$。相手は端点差から相殺され、$\Delta E=\sum_jE(F_j)-E(P)$。 [R2](#r2) |
| 準位移行付き解離 `dissociation_with_level_transfer` | イオン `O₂ + Ar⁺* → 2 O + Ar⁺`、中性 `SiH₄ + Ar* → SiH₃ + H + Ar` | ○ / △ / △ | 同じ親分割に加え $X\to X'$ が準位変更。$\Delta E=\sum_j E(F_j)-E(P)+\delta_X$。消光として読むなら $\delta_X<0$ を個別に確認する。過程名自体は昇降を固定しない。 [R11](#r11) |
| 共通準位移行 `level_transfer` | イオン `Ar⁺* + Ar → Ar⁺ + Ar*`、中性 `A(v=1) + B(v=0) → A(v=0) + B(v=1)` | ○ / ― / △ | $(2,0)\to(2,0)$ で各参加粒子を状態保持または準位変更に対応づけ、$\Delta E=\sum_i\delta_i$。左右の状態集合が同じ交換には役割対応が必要。準位の共鳴幅や衝突選択則は未評価。 [R5](#r5) |
| 衝突電離 `collision_ionization` | イオン `Ar⁺ + O₂ → Ar⁺ + O₂⁺ + e`、中性 `Ar + O₂ → Ar + O₂⁺ + e` | ○ / × / △ | 整数量論の $(2,0)\to(2,1)$、標的 $q_T\ge0$ から $q_{T'}=q_T+1$。相手は状態保持か準位変更。対応基底標的なら $\Delta E=IE_{q_T}(T)+\delta_X$、相手保持なら $\delta_X=0$。 |
| 正味群移動 `net_group_transfer` | イオン `H₃⁺ + NH₃ → H₂ + NH₄⁺`、中性 `H + SiH₄ → H₂ + SiH₃` | ○ / × / ― | $(2,0)\to(2,0)$、$\mathbf a(D)-\mathbf a(D')=\mathbf a(A')-\mathbf a(A)=\mathbf g$、$q_D-q_{D'}=q_{A'}-q_A$。両側の保持部分の核種対応を調べる。プロトン移動では同温度の共役対で $\Delta H=PA(D')-PA(A)$、同温度・同標準圧の共役対で $\Delta G^\circ=GB(D')-GB(A)$。これらは0 K端点差と別計算。[PA・GBの計算](../src/reactgen/screening.py)・[R8](#r8) [R3](#r3)・[R7](#r7)・[R14](#r14)・[R4](#r4)・[R17](#r17) |
| 正味群交換 `net_group_exchange` | イオン `SiH₃⁺ + SiCl₄ → SiH₂Cl⁺ + SiHCl₃`、中性 `SiH₄ + SiCl₄ → SiH₃Cl + SiHCl₃` | ○ / × / ― | $(2,0)\to(2,0)$、組成分割が変わる。$\mathbf a(D')=\mathbf a(D)-\mathbf g+\mathbf h$、$\mathbf a(A')=\mathbf a(A)-\mathbf h+\mathbf g$、$q_D=q_{D'}$、$q_A=q_{A'}$。両保持部分は非空で、核種対応を確認する。 |
| 正味会合 `net_association` | イオン `SiH₃⁺ + SiH₄ → Si₂H₇⁺`、中性 `SiH₂ + H₂ → SiH₄` | ○ / × / ― | $(2,0)\to(1,0)$、保存則で $\mathbf a(P)=\mathbf a(D)+\mathbf a(A)$。同じ式で別の結合編集が候補になり得る。固定一生成物には上記の捕獲条件を適用する。 [R6](#r6)・[R7](#r7)・[R4](#r4) |
| 副生成物付き会合 `net_association_loss` | イオン `SiH₃⁺ + SiH₄ → Si₂H₅⁺ + H₂`、中性 `SiH₂ + SiH₄ → Si₂H₄ + H₂` | ○ / × / ― | $(2,0)\to(2,0)$、$C_{\mathrm{in}}\ne C_{\mathrm{out}}$。生成は有限の離脱群 $\mathbf g$ から $\mathbf a(P)=\mathbf a(D)+\mathbf a(A)-\mathbf g$ を作る。整合判定は二体出口と組成の再配分までを確認する。同じ端点を持つ群移動・交換もあり、中間体の会合と脱離を特定するには独立の資料が必要。 [R3](#r3)・[R13](#r13)・[R4](#r4) |
| 反応性散乱 `reactive_scattering` | イオン `Ar⁺ + O₂ → Ar + O₂⁺`、中性 `CF₃ + O → COF₂ + F` | △ / × / ― | $(2,0)\to(k,0)$、$k\ge2$、$S_{\mathrm{in}}\ne S_{\mathrm{out}}$。広い式形の判定なので、イオンの例の電荷移行を識別するには対応する専用過程の判定を使う。 [R20](#r20)・[R23](#r23) |
| イオン対生成 `ion_pair_formation` | イオン `X⁺ + AB → X⁺ + A⁺ + B⁻`、中性 `X + AB → X + A⁺ + B⁻` | ○ / △ / ― | 状態を保つ相手と、中性親の分裂で正負各一電荷が現れる出口を照合する。一意な対応を持つ同じ枝は衝突誘起解離としても検索できる。[分類の実装](../src/reactgen/fragmentation.py) |

表の非解離形と別に、衝突電離では標的が分裂する出口も扱います。親由来の全断片、標的の電荷合計の変化、電子放出、相手の状態保持または準位変更を照合します。分裂する標的のエネルギーには対応する全出口と親の差を使います。非解離の親のIEはその差と定義が異なります。[重粒子分裂の実装](../src/reactgen/fragmentation.py)

## イオン衝突

この区分では入射粒子の少なくとも一方がイオンです。自由電子を反応物に含む場合は電子衝突の区分で調べます。

電荷移行では一方の粒子の電荷変化が他方と相殺する。保存則を満たしても、両方の出口を同じ核組成・相・対応する核種／構造で照合できるかが別に残る。基底・一価の専用エネルギー差は、対応する相手と出口の照合ができた場合に使う。適格な差の宣言範囲 $[L_s,U_s]$ と導出範囲 $[L_d,U_d]$ の比較では、$\max(L_s,L_d)\le\min(U_s,U_d)$ または換算の許容差内であれば整合、離れていれば不整合、必要な値の不足・競合は未確定。[電荷移行と中和の式形](../src/reactgen/process.py)・[電荷移行のエネルギー差](../src/reactgen/assessment.py)・[宣言値の比較](../src/reactgen/assessment.py)

| 過程 | 反応式の例 | 式 / 結合 / 準位 | 照合する条件とエネルギーの読み方 |
|---|---|:---:|---|
| 電荷移行 `charge_exchange` | `Ar⁺ + O₂ → Ar + O₂⁺`、負電荷の例 `O⁻ + F → O + F⁻` | ○ / ― / ― | $(2,0)\to(2,0)$、$C_{\mathrm{in}}=C_{\mathrm{out}}$、$S_{\mathrm{in}}\ne S_{\mathrm{out}}$、$\Delta q_A=-\Delta q_B\ne0$。$A^++B\to A+B^+$ の基底端点では $\Delta E=IE_0(B)-IE_0(A)$。$A^-+B\to A+B^-$ なら $\Delta E=EA(A)-EA(B)$。 [R2](#r2)・[R7](#r7) |
| 共鳴電荷交換 `resonant_charge_exchange` | `Ar⁺ + Ar → Ar + Ar⁺` | ○ / ― / ― | $(2,0)\to(2,0)$、$S_{\mathrm{in}}=S_{\mathrm{out}}$、イオンと中性の核種・構造が対応。端点の差はゼロ。交換と弾性は同じ式でも過程を分けて保存する。 [R18](#r18) |
| 相互中和 `mutual_neutralization` | `O₂⁺ + O⁻ → O₂ + O` | ○ / ― / ― | 入口の電荷対 $(-1,+1)$、出口は $(0,0)$、重粒子は二対二で組成の対応を保持。例の基底端点では $\Delta E=EA(\mathrm O)-IE_0(\mathrm{O_2})$。 [R6](#r6) |
| 解離性電荷移行 `dissociative_charge_transfer` | `O₂⁺ + O⁻ → 3 O` | ○ / × / ― | $(2,0)\to(k+1,0)$、$k\ge2$、$q(X')\ne q(X)$。$\sum_j q(F_j)-q(P)=q(X)-q(X')$。一方の親の分割があるため、非解離の電荷移行差だけでは収支が閉じない。 [R2](#r2) |
| 衝突脱離 `collisional_detachment` | `F⁻ + CF₄ → F + CF₄ + e` | ○ / ― / ― | $(2,0)\to(2,1)$、$q(P)<0$、$q(P')=q(P)+1$、$X'=X$。例の端点差は $EA(\mathrm F)$。 [R2](#r2) |
| 解離性衝突脱離 `dissociative_detachment` | `AB⁻ + Ar → A + B + Ar + e` | ○ / × / ― | $(2,0)\to(k+1,1)$、$k\ge2$、$q(P)<0$、$X'=X$、$\sum_jq(F_j)=q(P)+1$。一価基底親が中性基底断片になる形では $\Delta E=D_0(AB)+EA(AB)$。 |
| 会合性脱離 `associative_detachment` | `H⁻ + H → H₂ + e` | ○ / × / ― | 整数量論の $(2,0)\to(1,1)$、入口に負イオンを少なくとも一つ含む。全式の保存で出口電荷を照合する。電子も出口粒子なので、複数出口の $M\ge0$ を適用する。[ビーム衝突実験](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.84.052709) |
| イオン誘起励起 `ion_induced_excitation` | `Ar⁺ + Ar → Ar⁺ + Ar(1s5)` | ○ / ― / ○ | $(2,0)\to(2,0)$、一者の準位変更で $\delta_1>0$、もう一者は状態保持。$\Delta E=\delta_1$。 |
| イオン誘起脱励起 `ion_induced_deexcitation` | `Ar⁺ + Ar(1s5) → Ar⁺ + Ar` | ○ / ― / ○ | 一者の準位変更で $\delta_1<0$、もう一者は状態保持。$\Delta E=\delta_1$。 |

## 中性粒子衝突

消光と振動緩和では、下降する粒子と状態を保つ相手を区別する。Penning電離では電子励起供与体の下降と標的の電離を照合した後、適用可能な場合に独立のエネルギー比較を行う。[準位方向](../src/reactgen/process.py)・[IUPAC Penning電離](https://goldbook.iupac.org/terms/view/12520)・[Penning電離の宣言比較](../src/reactgen/assessment.py)

| 過程 | 反応式の例 | 式 / 結合 / 準位 | 照合する条件とエネルギーの読み方 |
|---|---|:---:|---|
| 非解離消光 `quenching` | `Ar(1s5) + SiH₄ → Ar + SiH₄` | ○ / ― / ○ | $(2,0)\to(2,0)$、一者の準位変更で $\delta_1<0$、相手は状態保持。$\Delta E=\delta_1$。 [R5](#r5)・[R11](#r11) |
| 振動緩和 `v_t_relaxation` | `SiH₄(ν₄=1) + Ar → SiH₄ + Ar` | ○ / ― / ○ | 一者が振動励起から基底または別振動準位に下降し、$\delta_1<0$、相手は状態保持。全端点差は $\Delta E=\delta_1$。個々の粒子への並進分配は出力しない。 |
| 回転緩和 `r_t_relaxation` | `CO(J=1) + Ar → CO(J=0) + Ar` | ○ / ― / ○ | 一者が回転励起から基底または別回転準位へ下降し、$\delta_1<0$、相手は状態保持。対応する核種・電子項・振動状態の準位資料を用いる。 |
| Penning電離 `penning_ionization` | `Ar(1s5) + NO → Ar + NO⁺ + e` | ○ / ― / ○ | 整数量論の $(2,0)\to(2,1)$、標的は $q_{T'}=q_T+1$、供与体は電子準位から $\delta_D<0$。基底標的・基底生成物では $\Delta E=IE_0(T)-\epsilon_D$。適格な宣言値の範囲では、$[\epsilon_{D,\min}+E_{\mathrm{COM}}-IE_{\max},\ \epsilon_{D,\max}+E_{\mathrm{COM}}-IE_{\min}]$ を比較し、全域非負なら整合、入射値が決まり全域負なら不整合、重なりや入射値不足なら未確定。入射値が省略された場合は運動項の下限0で成立を判定できる場合がある。 [R5](#r5) |
| 会合電離 `associative_ionization` | `He(2³S₁) + He(2³P₂) → He₂⁺ + e` | ○ / × / ― | 整数量論の $(2,0)\to(1,1)$、$q_A=q_B=0$、$q_{AB}=+1$ を照合。励起状態の支持と電離に足りるエネルギーは別の判定で確認する。[準位を指定したHe衝突実験](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.66.022703) |
| 同位体交換 `isotope_exchange` | `¹H + ²H₂ → ¹H²H + ²H` | ○ / △ / ― | 二体対二体で各量論係数1。入口原子 $a$ と離脱原子 $b$ は $Z_a=Z_b$、$A_a\ne A_b$。終端単結合を置換し、全原子の同位体と対応を照合する。例では $\Delta E=E(\mathrm{HD})+E(\mathrm D)-E(\mathrm H)-E(\mathrm{D_2})$。 |

## イオン・中性に共通する結合編集

同じ原子番号付けで入口グラフ $G_{\mathrm{in}}$ に指定編集 $\mathcal T$ を再生し、$\mathcal T(G_{\mathrm{in}})=G_{\mathrm{out}}$ を、生成粒子ごとの原子対応・結合・形式電荷・ラジカルの表現を含めて照合する。以下で $b_{ij}$ は結合次数、$r_i$ はRDKit上のラジカル電子数、$f_i$ は形式電荷。0は結合なし。構造を同定できない枝と、再生したグラフが一致しない枝は別の結論になる。$\Delta E$ と衝突条件は、照合した出口粒子について共通式を使う。[構造編集の再生と照合](../src/reactgen/structure.py)・[R10](#r10)

| 過程 | 反応式の例 | 式 / 結合 / 準位 | 再生する局所条件 |
|---|---|:---:|---|
| H引抜き `radical_abstraction` | `H + SiH₄ → H₂ + SiH₃` | △ / ○ / ― | 供与中心 $c$ と水素 $h$ の $b_{ch}:1\to0$、引抜き側 $a$ との $b_{ah}:0\to1$。$\Delta r_a=-1$、$\Delta r_c=+1$。 [R4](#r4)・[R17](#r17) |
| 置換 `substitution` | `F + SiH₄ → SiH₃F + H` | △ / ○ / ― | 中心 $c$ と離脱原子 $l$ の $b_{cl}:1\to0$、攻撃原子 $a$ と中心の $b_{ac}:0\to1$。ラジカル型は $(\Delta r_a,\Delta r_l)=(-1,+1)$、ヘテロリティック型は $(\Delta f_a,\Delta f_l)=(+1,-1)$。 [R4](#r4) |
| ラジカル付加 `radical_addition` | `CH₃ + C₂H₄ → C₃H₇` | △ / ○ / ― | 二重結合の近側 $n$、遠側 $f$ に対し $b_{nf}:2\to1$、$b_{an}:0\to1$。$(\Delta r_a,\Delta r_f)=(-1,+1)$。 |
| ラジカル再結合 `radical_recombination` | `2 CH₃ → C₂H₆` | △ / ○ / ― | 二つのラジカル中心で $b_{ab}:0\to1$ と $(\Delta r_a,\Delta r_b)=(-1,-1)$。 |
| 配位付加 `coordinate_addition` | `NH₃ + BCl₃ → H₃N–BCl₃` | △ / ○ / ― | 対応する供与・受容中心に配位結合を形成。生成側の電荷分離表現では $b_{da}:0\to1$ と $(\Delta f_d,\Delta f_a)=(+1,-1)$。宣言された配位結合型の編集も供与・受容条件を照合する。 |
| 挿入 `insertion` | `SiH₂ + H₂ → SiH₄` | △ / ○ / ― | 元の結合 $b_{ab}:1\to0$、挿入中心 $c$ との $b_{ac},b_{cb}:0\to1$、$\Delta r_c=-2$。 [R4](#r4) |
| ラジカル不均化 `radical_disproportionation` | `CH₃ + C₂H₅ → CH₄ + C₂H₄` | △ / ○ / ― | β位 $b$ の $b_{bh}:1\to0$、受容側 $a$ の $b_{ah}:0\to1$、隣のラジカル中心 $c$ との $b_{bc}:1\to2$。$(\Delta r_a,\Delta r_c)=(-1,-1)$。 |

これらの編集は明示された構造と粒子対応について検査します。組成で同じ移行・会合を記述できる場合にも、編集の適用には原子の位置対応が必要です。固定一生成物の安定化や、編集の途中に存在する構造・障壁・実際の分岐にはそれぞれの根拠を使います。[局所構造の照合](../src/reactgen/structure.py)

![Ar⁺準位への割当て、O₂の分割と放出電子数、等価なD原子の結合編集、到達した状態を使って未処理の衝突対を深さ順に展開する手順](figures/03_generation/03_generation.svg)

候補の状態と式は、次の規則で生成します。(a) 核を保って電荷を変え、資料にある二つのAr⁺準位を別候補にします。(b) 同じOとOの分割でも、断片の電荷で放出電子数が変わります。(c) ¹HとD₂の同位体交換では、等価な二つのDのどちらと結合を作っても有向チャネルは1件で、原子対応が2通り残ります。生成物の内部状態は未指定として保持します。(d) 未処理の衝突対を浅い深さから展開し、上限に達した対は未展開として記録します。候補として生成されたことは、その枝が実際に起きることを示しません。

## 範囲を別判断するもの

自動生成は単価中心の有限探索で、外部記録に明示された多価状態も候補として扱える。単分子過程は内部エネルギーとその準備条件、表面過程は材料・表面状態と収支の境界、放射・第三体安定化は外部へのエネルギー受け渡しを扱う。これらの詳細機構は気相二体衝突とは別のモデル範囲に置く。明示式の `three_body_association` では、第三体を保持し、残る入射二粒子と一生成物を整数量論で照合する。単一親の解離も整数個の断片を要求する。安定化や親の活性化を評価するには、対応するモデルと条件が必要になる。[式の判定](../src/reactgen/process.py)・[Canteraの三体反応](https://cantera.org/stable/reference/kinetics/reaction-rates.html#three-body-reactions)・[IUPACの分子度](https://goldbook.iupac.org/terms/view/M03989)・[IUPACの解離](https://goldbook.iupac.org/terms/view/D01801)

表面再結合は、壁の指定に加え、同じ元素組成比を保つ中性種が、より大きな中性生成物にまとまる気相側の式を確認する。表面中和では荷電粒子一個と中性生成物一個の核構成の対応を確認する。壁との物質・電荷収支と実際の表面機構には、表面状態と交換量の根拠が必要になる。

### DNT向け出力の役割

DNT向け出力は、保存済みのイオン–中性粒子チャネルと対応する物性を、粒子対・反応式に結び付けます。入口と出口が実際に供給から到達できるかは、選んだ反応集合の経路で確認します。双極子の宣言点値から示すモデル候補と、ソルバーでの実際の適用は区別します。

DNT+は非極性標的、DNT+DMは永久双極子を持つ標的を扱います。利用側は対象への物性の適用、入出射の役割とチャネル、相互作用パラメータ、エネルギー格子、ソルバー形式を指定します。[DNT+ 原論文](https://doi.org/10.1116/6.0002098)・[DNT+DM 原論文](https://doi.org/10.1116/6.0003762)・[出力の仕様](output_reference.md#dnt向けの出力)

## 製造用途で確認する候補

同じ気体でも、装置領域へ届く粒子や必要な輸送量により優先する候補が変わります。既存の実験・モデルをもとに調査対象を絞る観点を示します。装置における反応の割合や支配性は、その領域の供給・条件・速度を使って評価します。[プラズマ科学の技術課題](#r0)・[エッチングの反応と輸送](#r16)

| 装置・運転条件 | 調査する対象 |
|---|---|
| **フルオロカーボンの直接エッチング** | 電子による解離・電離と、活性断片の生成・消費。入射イオンの種類・エネルギーを追う場合は電荷交換と、到達可能な衝突誘起解離・解離性電荷移行も優先する。[R2](#r2)・[R15](#r15)・[R16](#r16)・[R18](#r18) |
| **電気陰性ガス・負イオンを含む放電** | 解離性付着を電子の消失と陰イオンの生成に結び付け、相互中和・衝突脱離を陰イオンの消失枝として確認する。[R2](#r2)・[R6](#r6)・[R22](#r22) |
| **シラン系PECVD** | SiHₓの生成・消費。H₂が多い条件ではH引抜き、NH₃混合ではプロトン移動と副生成物付き会合を繰り上げる。[R3](#r3)・[R4](#r4)・[R17](#r17) |
| **リモートクリーニング・酸化物PEALD** | プラズマ源では原料解離と電荷収支、下流では対象ラジカルの供給・消費。イオン衝突の優先順位は下流でのイオン到達や装置構成に応じて変わる。[R12](#r12)・[R19](#r19)・[R24](#r24) |
| **希ガス準安定種を含む系・アフターグロー** | 入口の準安定種を特定し、非解離消光、解離を伴う消光、Penningや段階電離を候補として確認する。[R5](#r5)・[R11](#r11) |

## 実行例

以下は、利用する状態・資料と比較点を明示して候補経路を調べる例です。コマンドの `--evidence registry` は開発ツリーの研究用Registryを指します。ソース配布物だけで試す場合は、必要な状態記録を含む弾性散乱例を使えます。記載したエネルギーは各衝突を比較する入力点です。値・判定・未確定理由は実行した条件と資料の保存結果で確認します。探索上限で未展開の枝があった場合も、保存済みの候補を調べられます。[同梱例の実行手順](../README.txt)・[経路モードの仕様](output_reference.md#計算と経路)

### Arの段階電離を通常入力で辿る

`argon_case.yaml` に中性Ar、電子供給、基底状態と準安定状態の電子衝突エネルギーを指定する。二段の経路を確認するため探索深さを2にする。

```yaml
case:
  gases: [Ar]
  supplies: [e]
exploration:
  limits: {max_depth: 2, max_atoms: 1, max_reactions: 300, expand_unresolved_states: false}
assessments:
  append:
    - layer: collision
      pairs:
        - {projectile_state: e, target_state: Ar, collision_energy_eV: 12, collision_energy_frame: com}
        - projectile_state: e
          target_state: Ar@1s5
          collision_energy_eV: 5
          collision_energy_frame: com
```

研究用Registryの `Ar@1s5` はAr Iの `3p⁵(²P°₃⁄₂)4s ²[3/2]°₂` に対応します。この準位の基底からの差と、基底Arの電離エネルギーを使う例です。

```powershell
rgen analyze --input argon_case.yaml --evidence registry --out ar_level
rgen view ar_level --kind reaction-network --require collision_energy_necessary_condition=pass --target Ar+@ground
rgen view ar_level --kind report --require collision_energy_necessary_condition=pass --target Ar+@ground
```

比較する差は、基底Arの直接電離に約15.7596 eV、Ar(1s5)の励起に約11.5484 eV、同準位からの電離に約4.2113 eVです。12 eVの入射では直接電離の差に届かず、励起の差に届きます。二段目で指定した5 eVと比較し、エネルギー必要条件を満たした枝を `--require collision_energy_necessary_condition=pass` で調べます。比較点を3 eVに変える場合は二段目だけがその端点差を下回ります。各段の適用対と到達性は保存結果で確認します。人口、寿命、同じ電子による連続衝突や発生率には別の入力が必要です。[Ar(1s5)の出典](https://physics.nist.gov/PhysRefData/Handbook/Tables/argontable5.htm)・[Arの電離エネルギー](https://physics.nist.gov/cgi-bin/ASD/ie.pl?spectra=argon&units=1)

### NF₃・SiH₄の状態別候補を比較する

`rgen analyze --input case.yaml --evidence registry --out result` で、たとえば次の入力から基底SiH₄に対する衝突を比較できます。NF₃またはNFを調べる場合は `gases` と `target_state` の両方を対象に合わせます。同じ衝突対の異なるエネルギーは、各点を別々の入力・出力先で比較します。`result/judgments/collision.csv` で各枝の判定と適用した入射条件を確認できます。

```yaml
case:
  gases: [SiH4]
  supplies: [e]
exploration:
  limits: {max_atoms: 5, max_depth: 1, expand_unresolved_states: false}
assessments:
  append:
    - layer: collision
      single: {projectile_state: e, target_state: SiH4, collision_energy_eV: 3, collision_energy_frame: com}
```

| 重心系の入力点 | 探す候補と読み方 |
|---|---|
| e＋NF₃、13 eV | NF₂＋Fの解離、親の電離、NF₂⁺＋Fの解離性電離を分けます。 |
| e＋NF、2 eV | a¹Δとb¹Σ⁺への励起を、同じ基底に対する分光値で比較します。 |
| e＋SiH₄、3 eV | H₂を生じる一重項・三重項のSiH₂出口、SiH₃＋Hの解離、SiH₃⁻＋Hの解離性付着で、出口を指定して差を比較します。 |
| e＋SiH₄、0.11 eVと0.12 eV | ν₄=1への励起について、帯起源を含む資料が指定の端点と全内部差に使えるかを確認します。 |

量の参照には0 K形成量、対応する電荷段の断熱IE・EA、状態を帰属した分光値を使います。エネルギー判定を比較する前に、枝の出口と使われた根拠が対応するか、未指定自由度が残るかを確認します。[科学量の定義と反応エネルギー](registry_data_guide.md#科学量の定義と反応エネルギー)

### CF₄/O₂の酸化経路を調べる

次の `fluorocarbon.yaml` は、供給電子によるCF₄とO₂の解離、その生成物CF₃とOの衝突を個別に比較する入力例です。衝突エネルギーは各枝を調べる指定点です。

```yaml
case:
  gases: [CF4, O2]
  supplies: [e]
exploration:
  limits: {max_atoms: 5, max_depth: 2, max_reactions: 700, expand_unresolved_states: false}
assessments:
  append:
    - layer: collision
      pairs:
        - {projectile_state: e, target_state: CF4, collision_energy_eV: 12, collision_energy_frame: com}
        - {projectile_state: e, target_state: O2, collision_energy_eV: 12, collision_energy_frame: com}
        - {projectile_state: CF3, target_state: O, collision_energy_eV: 0.1, collision_energy_frame: com}
```

```powershell
rgen analyze --input fluorocarbon.yaml --evidence registry --out fluorocarbon_result
rgen view fluorocarbon_result --kind report --target COF2@ground
rgen view fluorocarbon_result --kind reaction-network --target COF2@ground
rgen view fluorocarbon_result --kind csv --judgment collision --verdict pass
```

反応表から `CF₃ + O → COF₂ + F` の枝を選ぶときは、保存された反応IDを `view --target COF2@ground --terminal-reaction ID` に指定し、その枝を支えるCF₄とO₂の前段解離を確認します。同じIDを `records --target ID --quantity state_energy_difference_eV --detail` に渡すと、端点量と出典を確認できます。化学式で表した多原子種の構造同定や、端点差が指定衝突に適用できるかは保存判定を参照します。選択した枝に届かない場合は、必要な共反応物と未展開範囲を確認します。[ATcTの形成量](https://atct.anl.gov/Thermochemical%20Data/version%201.228/)・[同じ混合系の一次研究](#r20)

### 明示同位体からHDへの候補経路を調べる

`isotope_case.yaml` では、¹H原子と、電子基底状態の `v=0,J=0` にあるD₂を供給する。`gases` は中性基底ガスの化学式を受け付けるので、Hの核種を `structures` で指定し、内部状態まで指定したD₂を `supplies` に置く。構造編集にはRDKitを使う。プロジェクトのソースディレクトリから `python -m pip install ".[structure]"` で構造機能を導入できる。

```yaml
case:
  gases: [H]
  supplies: ['H2@v=0,J=0;kind=ground;structure=smiles:[2H][2H]']
  structures: {H: '[1H]'}
exploration:
  limits: {max_depth: 1, max_atoms: 2}
assessments:
  append:
    - layer: collision
      single:
        collision_energy_eV: 0.10
        collision_energy_frame: com
        projectile_state: 'H@ground;structure=smiles:[1H]'
        target_state: 'H2@v=0,J=0;kind=ground;structure=smiles:[2H][2H]'
```

`isotope_evidence.yaml` には4端点の定義と原資料のD₀を保存します。分子の `kind: ground` は電子基底状態、ラベル `v=0,J=0` は振動・回転状態です。原子端点はH(1s)・D(1s)とし、ここでの粒度は超微細構造を含まない原子基底状態です。D₂とHDの解離量を同じ原子端点へ対応させると、交換反応では原子の寄与が相殺され、端点差は `D₀(D₂) − D₀(HD) ≈ 0.04247 eV` となります。この差は指定した解離端点を参照しています。[LiuらのD₂の解離量](https://pubmed.ncbi.nlm.nih.gov/20423175/)・[SprecherらのHDの解離量](https://doi.org/10.1063/1.3483462)・[同論文の式 (1) と表III（著者公開PDF）](https://www.few.vu.nl/~wimu/Publications/Sprecher-HD-2010.pdf#page=4)

最初の4記録は状態・核種・構造の確認範囲で候補を明示導入する。HDとDの定義は生成先の同定に使い、入力供給には加えない。後の2記録は解離量だけを審査した参照専用の `energy_relation` で、解離や交換チャネルの観測支持を宣言しない。反応式はCaseへ追加せず、機械生成の構造交換を調べる。

```yaml
snapshot_version: 3
kind: scientific_record
records:
- species: 'H2@v=0,J=0;kind=ground;structure=smiles:[2H][2H]'
  phase: gas
  candidate_scope: nominate
  existence: confirmed
  existence_source: 'D2 electronic ground state, v=0,J=0; D(1s) dissociation endpoints'
  tier: reviewed
  status: reviewed
  review_scope: [state_existence, structure_identity]
  source: {url: 'https://doi.org/10.1063/1.3374426'}
- species: 'H2@v=0,J=0;kind=ground;structure=smiles:[1H][2H]'
  phase: gas
  candidate_scope: nominate
  existence: confirmed
  existence_source: 'HD electronic ground state, v=0,J=0; H(1s) and D(1s) dissociation endpoints'
  tier: reviewed
  status: reviewed
  review_scope: [state_existence, structure_identity]
  source: {url: 'https://doi.org/10.1063/1.3483462'}
- species: 'H@ground;structure=smiles:[1H]'
  phase: gas
  candidate_scope: nominate
  existence: confirmed
  existence_source: 'H(1s) ground endpoint in HD dissociation'
  tier: reviewed
  status: reviewed
  review_scope: [state_existence, structure_identity]
  source: {url: 'https://doi.org/10.1063/1.3483462'}
- species: 'H@ground;structure=smiles:[2H]'
  phase: gas
  candidate_scope: nominate
  existence: confirmed
  existence_source: 'D(1s) ground endpoint in D2 and HD dissociation'
  tier: reviewed
  status: reviewed
  review_scope: [state_existence, structure_identity]
  source: {url: 'https://doi.org/10.1063/1.3483462'}
- reaction: 'H2@v=0,J=0;kind=ground;structure=smiles:[2H][2H] -> 2 H@ground;structure=smiles:[2H]'
  family: neutral
  type: dissociation
  candidate_scope: reference_only
  channel_scope: energy_relation
  energy_properties:
    delta_e_eV:
      value: 36748.36286
      unit: cm^-1
      definition: products_minus_reactants
      formation_reference: {temperature_K: 0}
      tier: reviewed
      status: reviewed
      review_scope: [delta_e_eV]
      source: {url: 'https://doi.org/10.1063/1.3374426'}
- reaction: 'H2@v=0,J=0;kind=ground;structure=smiles:[1H][2H] -> H@ground;structure=smiles:[1H] + H@ground;structure=smiles:[2H]'
  family: neutral
  type: dissociation
  candidate_scope: reference_only
  channel_scope: energy_relation
  energy_properties:
    delta_e_eV:
      value: 36405.78366
      unit: cm^-1
      definition: products_minus_reactants
      formation_reference: {temperature_K: 0}
      tier: reviewed
      status: reviewed
      review_scope: [delta_e_eV]
      source: {url: 'https://doi.org/10.1063/1.3483462'}
```

```powershell
rgen analyze --input isotope_case.yaml --evidence isotope_evidence.yaml --out isotope_result
rgen view isotope_result --kind report --target 'H2@v=0,J=0;kind=ground;structure=smiles:[1H][2H]'
```

保存結果では `isotope_exchange` の原子対応と `state_energy_difference_eV` に使ったD₀を確認します。この参照端点差は約0.0424744 eVなので、入射COM 0.10 eVと0.02 eVはその上下の比較点です。入射点を変えて比較する場合は個別に実行し、各出力で全内部状態の対応と適用した衝突対を確認します。障壁、状態別の散乱確率や角度分布には個別の資料が必要です。[H＋D₂の反応実験](https://pubmed.ncbi.nlm.nih.gov/17810201/)

## 参考文献と、ここで使う根拠

製造用途との関係、特定条件での実験・理論結果、データ定義、ソフトウェア表現の根拠を区別する。

| 参照 | 文献・公式資料 | 本書で裏付ける内容と限定 |
|---|---|---|
| <a id="r0"></a>R0 | DOE FES, [Plasma Science for Microelectronics Nanofabrication](https://science.osti.gov/-/media/fes/pdf/2023/DOE_FES_PlasmaScience_Semiconductors_Final.pdf), 2023, PRO3 pp.29–34 | 半導体用低温プラズマの解離・電離・励起・付着・弾性とイオン・中性粒子の衝突資料の必要性を整理した公式報告。個別反応の実証ではない |
| <a id="r1"></a>R1 | Christophorou & Olthoff, [Electron Interactions With Cl2](https://www.nist.gov/publications/electron-interactions-cl2), 1999, [評価本文](https://srd.nist.gov/jpcrdreprint/1.556036.pdf) | 弾性、回転／振動、解離、電離、付着、ion-pairの量と測定を評価。Cl2の条件を他のガスへ流用しない |
| <a id="r2"></a>R2 | Peko et al., [Ion-Molecule Reactions and Ion Energies in CF4 Discharges](https://www.nist.gov/publications/ion-molecule-reactions-and-ion-energies-cf4-discharges), 1999, [原論文](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=15076) | CF3+/F+のCID・解離性電子移行、F−の衝突脱離を実測。数百eV未満の測定とTownsend条件であり、放電バルクでの全衝突対への重要性を意味しない |
| <a id="r3"></a>R3 | Haller, [Ion-molecule reactions in the silane-ammonia system](https://doi.org/10.1021/j100373a047), 1990 | フーリエ変換質量分析でプロトン移動、脱離を伴う付加、電荷移動・水素移動を区別。生成イオンが同じ速度で連鎖成長するとは限らない |
| <a id="r4"></a>R4 | Kovačević & Pivac, [Reactions in silicon–nitrogen plasma](https://doi.org/10.1039/C6CP05395E), 2017, [著者機関の公開本文](https://fulir.irb.hr/3327/1/Kovacevic_Pivac-2017-PhysChemChemPhys-Si_N_plasma_reactions.pdf) | PECVD SiH4/NH3の置換、ラジカル、シリレン、引抜きなどの理論研究 |
| <a id="r5"></a>R5 | Lymberopoulos & Economou, [Fluid simulations of glow discharges: Effect of metastable atoms in argon](https://www.chee.uh.edu/sites/chbe/files/faculty/economou/35_jap_metastables_93.pdf), J. Appl. Phys. 73, 3668, 1993 | 13.56 MHz Arの特定条件で準安定・段階電離・エネルギープーリングの結合を扱うモデル。全装置で主要とする根拠ではない |
| <a id="r6"></a>R6 | Gallagher, Howling & Hollenstein, [Anion Reactions in Silane Plasmas](https://www.nist.gov/publications/anion-reactions-silane-plasmas), 2002 | パルス放電・アフターグローの測定との比較でx=1–6の陰イオン成長、ラジカル付着、相互中和を扱う。小分子成長とダスト集団を分ける根拠 |
| <a id="r7"></a>R7 | [Ion/molecule reactions of silicon tetrafluoride](https://www.nokia.com/bell-labs/publications-and-media/publications/ionmolecule-reactions-of-silicon-tetrafluoride/), Bell Labs, 1984 | SiF₄由来イオンによる付加体形成、ハロゲン化物イオンの引抜き、電荷移動、断片生成をフーリエ変換質量分析で調査。特定の混合ガスでの実験 |
| <a id="r8"></a>R8 | NIST WebBook, [Gas-Phase Ion Thermochemistry](https://webbook.nist.gov/chemistry/ion/) | 断熱／垂直IE・EA、プロトン親和力・気相塩基性、電子の参照規約、出現エネルギー・障壁の定義。端点差と実発生を区別する基礎 |
| <a id="r9"></a>R9 | NIST ASD, [Energy Levels Help](https://physics.nist.gov/PhysRefData/ASD/Html/levelshelp.html) | 元素・イオン段階、準位・J・単位・注記の定義。各スペクトルのゼロ点から電荷段間の基準差は決まらない |
| <a id="r10"></a>R10 | [RDKit Book](https://www.rdkit.org/docs/RDKit_Book.html)、[RMG atom-labelled recipes](https://reactionmechanismgenerator.github.io/RMG-Py/reference/data/kineticsfamily.html) | 原子対応、電荷、ラジカル、結合編集の表現。RMGは反応変換の記法の参考資料 |
| <a id="r11"></a>R11 | Sansonnens et al., [The role of metastable atoms in argon-diluted silane radiofrequency plasmas](https://doi.org/10.1088/0022-3727/27/7/011), 1994, [著者機関の記録](https://libra.unine.ch/entities/publication/8e3408a1-0016-425f-b8e8-21a16d0e71b8) | 準安定原子によるシランの消光・解離の実験研究。解離を伴う消光を検討する根拠 |
| <a id="r12"></a>R12 | Hamilton et al., [Electron collisions with NF₃, NF₂ and NF](https://discovery.ucl.ac.uk/id/eprint/1559729/), 2017 | リモートプラズマ源のモデルで、NF₃と分解生成物NF₂・NF、NFの準安定状態を区別した計算 |
| <a id="r13"></a>R13 | Kessels et al., [Formation of large positive silicon-cluster ions in a remote silane plasma](https://pure.tue.nl/ws/files/1332539/588616.pdf), 1999 | リモートシランプラズマの質量分析と成長モデル。副生成物付き会合で有限のクラスター成長を検討する根拠 |
| <a id="r14"></a>R14 | Apeloig et al., [Hydride transfer from silanes to carbenium ions](https://cris.huji.ac.il/en/publications/does-hydride-ion-transfer-from-silanes-to-carbenium-ions-proceed-/), 1993 | 同じ正味式を与える同期ヒドリド移動と段階的な電子移動・H移動を比較した理論研究 |
| <a id="r15"></a>R15 | Nakano & Sugai, [Partial Cross Sections for Electron Impact Dissociation of CF₄ into Neutral Radicals](https://doi.org/10.1143/JJAP.31.2919), 1992, [原著抄録](https://cir.nii.ac.jp/crid/1572824502224935424) | 電子衝突によるCF₃・CF₂・CF生成を測定。CF₃生成の報告閾値12.5 eVと0 K端点差の区別に用いる。 |
| <a id="r16"></a>R16 | Huang et al., [Plasma etching of high aspect ratio features in SiO₂ using Ar/C₄F₈/O₂ mixtures](https://doi.org/10.1116/1.5090606), 2019, [著者公開本文](https://cpseg.eecs.umich.edu/pub/articles/JVSTA_37_031304_2019.pdf) | 特定条件の計算で、ラジカル・イオンの組成とウェハ到達流束を区別。エッチングで両方の供給経路を調べる根拠。 |
| <a id="r17"></a>R17 | Kessels et al., [Film growth precursors in a remote SiH₄ plasma used for high-rate deposition of hydrogenated amorphous silicon](https://doi.org/10.1116/1.1289541), 2000 | リモートAr/H₂/SiH₄成膜で、高H₂流量におけるH引抜きとSiH₃生成を検討。低H₂流量では異なるラジカル組成を報告。 |
| <a id="r18"></a>R18 | Mizutani & Hayashi, [Ion energy distribution at an r.f.-biased electrode in an inductively coupled plasma affected by collisions in a sheath](https://doi.org/10.1016/S0040-6090(00)01148-2), 2000 | 誘導結合エッチング装置の入射イオンエネルギー分布を測定。Ar/O₂のAr⁺・O₂⁺では、電荷交換を含むシースモデルで分布を定性的に説明した。 |
| <a id="r19"></a>R19 | Jung et al., [Effects of Ar Addition to O₂ Plasma on Plasma-Enhanced Atomic Layer Deposition of Oxide Thin Films](https://doi.org/10.1021/acsami.8b14244), 2018 | Ar添加を変えた特定の酸化物PEALD実験。プラズマ源のガス組成と成膜応答の関係を示す。 |
| <a id="r20"></a>R20 | Mogab, Adams & Flamm, [Plasma etching of Si and SiO₂—The effect of oxygen additions to CF₄ plasmas](https://doi.org/10.1063/1.325382), 1978 | CF₄/O₂のSi・SiO₂エッチング実験で酸素添加と生成物・F量を調査。 |
| <a id="r21"></a>R21 | Sieglaff et al., [Absolute partial cross sections for electron-impact ionization of CF₄ from threshold to 1000 eV](https://doi.org/10.1088/0953-4075/34/5/309), 2001 | CF₄の断片イオンごとの部分断面積を実測。支持の範囲は報告されたイオンまたはイオン対。 |
| <a id="r22"></a>R22 | Rapp & Briglia, [Total Cross Sections for Ionization and Attachment in Gases by Electron Impact. II. Negative-Ion Formation](https://doi.org/10.1063/1.1696958), 1965 | O₂・SF₆などについて解離性付着とイオン対生成を測定。電子衝突で生じる負イオンの全断面積を報告。 |
| <a id="r23"></a>R23 | Takahashi et al., [Kinetic Studies on the Reactions of CF₃ with O(³P) and H Atoms at High Temperatures](https://doi.org/10.1021/jp9819994), 1998 | CF₃＋O(³P)の生成物分岐を理論評価し、1900–2330 KでO原子の減衰を測定。COF₂＋Fの候補を支持する根拠として参照。 |
| <a id="r24"></a>R24 | [In₂O₃ film prepared by a PEALD process with balanced oxygen radical supply and ion bombardment damage](https://doi.org/10.1016/j.vacuum.2021.110411), 2021 | リモートO₂プラズマを用いたIn₂O₃のPEALD実験。照射時間によるラジカル供給とイオン入射の影響の違いを示す。 |
