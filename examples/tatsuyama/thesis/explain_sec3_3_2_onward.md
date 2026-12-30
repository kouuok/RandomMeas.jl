# 修論 第3.3.2節〜第3.4節の詳しい解説

修論 PDF の 18〜22 ページ(第3.3.2節「トレース距離による期待値誤差の最良の上界」から第3.4.3節「まとめ」まで)を、行間を埋めながら読むための資料です。

- 式番号・図番号は修論 PDF のものです(式(2.11) など)。
- **【補足計算】** と書いた部分は、論文には書いていない、理解のための計算です。新しい数値計算はしておらず、論文に載っている数値だけを使っています。論文に足す内容ではありません。
- 図3.3、図3.4、表3.1 は、1 次元の 56 系(14 通りの鎖 × $U=2,4,8,12$)のデータです。
- 前提知識が足りないと感じたら [README_basics.md](../README_basics.md) の該当節を参照してください。

---

## 0. 全体の流れ

第3.2節で分かったのは「系全体の近さ(大域的な忠実度 $F$)では分散低減率 $G$ は決まらない」ということでした。$G$ を決めるのは、観測量が作用する部分系 $A$ での期待値のずれ $\Delta$ だけです(式(2.11))。

そこで次の 2 つの問いが出てきます。

| 節 | 問い | 答え |
|---|---|---|
| 3.3 | 部分系 $A$ だけで測った「状態の近さ」のうち、どれが $\lvert\Delta\rvert$ をよく表すか | **トレース距離 $D_A$** は $\lvert\Delta\rvert$ の上界になり、多くの点でちょうど $\lvert\Delta\rvert=2D_A$。**局所的な忠実度 $F_A$** も上界を与えるが、$D_A$ より緩い |
| 3.4 | 同じ近似参照状態でも、観測量が変わると $G$ はどう変わるか | 観測量によって $G$ は 2 桁以上変わる。UHF は電荷の観測量に強く、スピンの観測量に弱い。和の観測量では各項の $\Delta$ が効く |

最後の結論は 1 文にまとめられます。**「$G$ は、観測量が作用する部分系で近似参照状態がどの成分を正しく再現しているかで決まる」**。

### 使う記号のおさらい

| 記号 | 意味 | 参照 |
|---|---|---|
| $\rho$ | 目標状態(量子計算機で作られる状態の代わりに、古典計算で求めた基底状態) | 第2.6.1節 |
| $\sigma$ | 近似参照状態(UHF、切断 MPS など) | 第2.5節 |
| $A$ | 観測量が作用する部分系(観測量が恒等演算子でない量子ビットの集合) | README_basics 2.4(「台」と呼んでいる) |
| $\rho_A,\ \sigma_A$ | 部分系 $A$ の外をトレースで消した縮約密度行列 | README_basics 2.6 |
| $x=\mathrm{Tr}[P\rho]$, $y=\mathrm{Tr}[P\sigma]$ | 目標状態と近似参照状態での期待値 | 第2.4節 |
| $\Delta=x-y$, $\varepsilon=\Delta/x$ | 期待値誤差とその相対値 | 第2.6.4節 |
| $G$, $G_{\max}$ | 分散低減率と、その上限値 | 式(2.11)、(2.12) |
| $F_A$, $D_A$ | 部分系 $A$ での忠実度とトレース距離 | 第2.6.4節、README_basics 2.7 |

大事な事実を 1 つ先に書いておきます。$P$ は部分系 $A$ にしか作用しないので、
$$\Delta=\mathrm{Tr}[P(\rho-\sigma)]=\mathrm{Tr}[P(\rho_A-\sigma_A)]$$
です。**$\Delta$ は差の行列 $X\equiv\rho_A-\sigma_A$ だけで決まります。** 以下では、この $X$ を何度も使います。

ノルムについて自信がなければ、先に次の「準備」の節を読んでください。知っていれば第1章に進んでかまいません。

---

## 準備 ノルムの定義と性質

第3.3節は「ノルム」という言葉を前提にしています。ここでは、この資料と論文を読むのに必要な範囲で、定義から順に説明します。ベクトルの場合から始め、行列の場合に進みます。

### N.1 ノルムとは:「大きさ」を 1 つの数で表す関数

ノルムとは、ベクトルや行列 $X$ に 0 以上の数 $\lVert X\rVert$ を対応させる関数で、次の 3 つの性質を満たすものです。

1. **正値性**:$\lVert X\rVert\ge0$ であり、$\lVert X\rVert=0$ となるのは $X=0$ のときだけ。
2. **定数倍**:どんな数 $c$ についても $\lVert cX\rVert=\lvert c\rvert\,\lVert X\rVert$。特に $\lVert -X\rVert=\lVert X\rVert$(向きを反転させても大きさは同じ)。
3. **三角不等式**:$\lVert X+Y\rVert\le\lVert X\rVert+\lVert Y\rVert$(寄り道すると遠回りになる)。

ノルムがあれば、2 つのもの $\rho,\sigma$ の**距離**を $\lVert\rho-\sigma\rVert$ で定義できます。トレース距離はこの形の距離です。

「大きさ」の測り方は 1 通りではありません。性質 1〜3 を満たせば、どれもノルムです。

### N.2 ベクトルのノルムの 3 つの例

ベクトル $v=(v_1,\dots,v_n)$ に対して、よく使うノルムが 3 つあります。

| 名前 | 定義 | $v=(3,-4)$ の場合 | 意味 |
|---|---|---|---|
| 1-ノルム | $\lVert v\rVert_1=\sum_i\lvert v_i\rvert$ | $3+4=7$ | 成分の絶対値の合計 |
| 2-ノルム | $\lVert v\rVert_2=\sqrt{\sum_i\lvert v_i\rvert^2}$ | $\sqrt{9+16}=5$ | ふつうの長さ(ピタゴラスの定理) |
| $\infty$-ノルム | $\lVert v\rVert_\infty=\max_i\lvert v_i\rvert$ | $4$ | いちばん大きい成分の絶対値 |

同じベクトルでも値が違いますが、どれも性質 1〜3 を満たします。一般に $\lVert v\rVert_\infty\le\lVert v\rVert_2\le\lVert v\rVert_1$ です。

### N.3 行列のノルム:固有値の並びにベクトルのノルムを当てはめる

この資料で扱う行列($\rho_A-\sigma_A$ やパウリ文字列 $P$)は、すべて**エルミート行列**です。エルミート行列は、固有値 $\lambda_1,\lambda_2,\dots$(すべて実数)と、互いに直交する長さ 1 の固有ベクトル $\lvert 1\rangle,\lvert 2\rangle,\dots$ を使って
$$X=\sum_k\lambda_k\lvert k\rangle\langle k\rvert$$
と書けます(固有値分解。README_basics 2.5 も参照)。

行列のノルムは、**固有値の並び $(\lambda_1,\lambda_2,\dots)$ に、N.2 のベクトルのノルムを当てはめたもの**として定義されます。

| 名前 | 記号 | エルミート行列での定義 | N.2 との対応 |
|---|---|---|---|
| トレースノルム | $\lVert X\rVert_1$ | $\sum_k\lvert\lambda_k\rvert$ | 1-ノルム |
| Hilbert–Schmidt ノルム | $\lVert X\rVert_2$ | $\sqrt{\sum_k\lambda_k^2}=\sqrt{\mathrm{Tr}[X^2]}$ | 2-ノルム |
| 作用素ノルム | $\lVert X\rVert_\infty$ | $\max_k\lvert\lambda_k\rvert$ | $\infty$-ノルム |

論文の第2.6.4節では、トレースノルムを「$X$ の特異値の和」と書いています。特異値は、エルミートでない行列にも使える一般化で、$X^\dagger X$ の固有値の平方根です。エルミート行列では、**特異値は固有値の絶対値 $\lvert\lambda_k\rvert$ に等しい**ので、上の表の定義と同じです。

**なぜ行列の成分ではなく固有値を使うのか.** 成分は基底(どの向きを軸に選ぶか)によって変わりますが、固有値は基底によりません。2 つの状態の違いの大きさが、人間が選んだ軸によって変わっては困るので、固有値で測ります。

**計算例 1(対角行列).** 1.4 で出てくる $X=\mathrm{diag}(u,-u,-u,u)$ は対角行列なので、対角成分がそのまま固有値です。
$$\lVert X\rVert_1=4\lvert u\rvert,\qquad\lVert X\rVert_2=2\lvert u\rvert,\qquad\lVert X\rVert_\infty=\lvert u\rvert .$$

**計算例 2(非対角行列).** $X=\begin{pmatrix}0&a\\a&0\end{pmatrix}$($a$ は実数)の固有値は $+a$ と $-a$ です。成分だけを見ると対角成分は 0 ですが、
$$\lVert X\rVert_1=2\lvert a\rvert,\qquad\lVert X\rVert_\infty=\lvert a\rvert$$
です。非対角成分もノルムにきちんと寄与します。

**計算例 3(パウリ文字列).** パウリ文字列 $P$ の固有値はすべて $\pm1$ なので、
$$\lVert P\rVert_\infty=1 .$$
論文の「その作用素ノルム(固有値の絶対値の最大値)は $\lVert P\rVert_\infty=1$」はこのことです。

### N.4 作用素ノルムのもう 1 つの意味:期待値の最大値

作用素ノルムは「その観測量の期待値が、絶対値でどこまで大きくなりうるか」を表します。長さ 1 のどんなベクトル $\lvert v\rangle$ についても
$$\lvert\langle v\vert O\vert v\rangle\rvert\le\lVert O\rVert_\infty$$
が成り立ちます。

**理由.** $\lvert v\rangle$ を $O$ の固有ベクトルで $\lvert v\rangle=\sum_jc_j\lvert j\rangle$ と展開すると($\sum_j\lvert c_j\rvert^2=1$)、
$$\langle v\vert O\vert v\rangle=\sum_j\mu_j\lvert c_j\rvert^2\qquad(\mu_j\text{ は }O\text{ の固有値})$$
です。これは固有値 $\mu_j$ を重み $\lvert c_j\rvert^2$ で平均したものなので、最小の固有値と最大の固有値の間に入ります。したがって絶対値は $\max_j\lvert\mu_j\rvert=\lVert O\rVert_\infty$ を超えません。

パウリ文字列なら $-1\le\langle v\vert P\vert v\rangle\le1$ です。これは「測定値が $\pm1$ なら、その平均も $-1$ と $+1$ の間に入る」という当たり前のことを言っています。1.2 の証明ではこの事実を使います。

### N.5 トレース距離

2 つの密度行列の**トレース距離**は
$$D(\rho,\sigma)=\frac12\lVert\rho-\sigma\rVert_1=\frac12\sum_k\lvert\lambda_k\rvert\qquad(\lambda_k\text{ は }\rho-\sigma\text{ の固有値})$$
です。部分系 $A$ に縮約した $\rho_A,\sigma_A$ で測ったものが $D_A$ です。

- 密度行列はトレースが 1 なので、$\mathrm{Tr}[\rho-\sigma]=\sum_k\lambda_k=0$ です。正の固有値の和と負の固有値の和は、絶対値が等しくなります。正の固有値の和が $D$ そのものです。
- $D$ は 0 から 1 の値をとります。$\rho=\sigma$ なら 0 です。直交する 2 つの純粋状態(例:$\lvert0\rangle$ と $\lvert1\rangle$)なら、差 $\mathrm{diag}(1,-1)$ の固有値は $\pm1$ なので、$D=\tfrac12(1+1)=1$ です。
- $\tfrac12$ を付けるのは、最大値を 1 にそろえるためです。

### N.6 Hölder の不等式と双対ノルム(ベクトルで考えると簡単)

論文の式(3.2) で使う 2 つの事実は、ベクトルで考えると直観的に分かります。

**Hölder の不等式(ベクトル版).** 2 つのベクトル $a,b$ について
$$\Bigl\lvert\sum_ia_ib_i\Bigr\rvert\le\sum_i\lvert a_i\rvert\lvert b_i\rvert\le\bigl(\max_i\lvert a_i\rvert\bigr)\sum_i\lvert b_i\rvert=\lVert a\rVert_\infty\lVert b\rVert_1 .$$
「各項の重み $a_i$ の絶対値を最大値で置き換えれば、和は大きくなる」というだけのことです。

**行列版.** 同じことが行列でも成り立ちます。
$$\lvert\mathrm{Tr}[OX]\rvert\le\lVert O\rVert_\infty\lVert X\rVert_1 .$$
$O=P$、$X=\rho_A-\sigma_A$ とすると、$\lVert P\rVert_\infty=1$ より $\lvert\Delta\rvert\le\lVert\rho_A-\sigma_A\rVert_1=2D_A$ です。行列版の証明は 1.2 で、固有値分解と N.4 を使って行います。

**双対ノルム(ベクトル版).** 上の不等式で等号を作るには、$a_i=\mathrm{sign}(b_i)$($b_i$ が正なら $+1$、負なら $-1$)と選べばよく、そのとき $\sum_ia_ib_i=\sum_i\lvert b_i\rvert$ です。したがって
$$\lVert b\rVert_1=\max_{\lVert a\rVert_\infty\le1}\sum_ia_ib_i$$
です。つまり「**1-ノルムは、$\infty$-ノルムが 1 以下のベクトルとの内積の最大値**」として書けます。このように一方のノルムで他方を表せる関係を、**双対**であるといいます。

**行列版.** 同様に
$$\lVert X\rVert_1=\max_{\lVert O\rVert_\infty\le1}\mathrm{Tr}[OX]$$
です(論文の「トレースノルムは作用素ノルムの双対ノルム」)。物理の言葉に直すと、「**期待値の絶対値が 1 を超えないすべての観測量の中で、期待値の差がいちばん大きくなるもの**を選ぶと、その差がちょうど $\lVert\rho_A-\sigma_A\rVert_1=2D_A$ になる」という意味です。最大を与える観測量は $O=\sum_k\mathrm{sign}(\lambda_k)\lvert k\rangle\langle k\rvert$ です(ベクトル版の $a_i=\mathrm{sign}(b_i)$ に対応します)。1.3 でこれを使います。

### N.7 線形汎関数とノルムの違い

2.4 の表で使う「線形汎関数」という言葉もここで定義しておきます。

行列 $X$ に数を対応させる関数 $f$ が**線形汎関数**であるとは、
$$f(aX+bY)=af(X)+bf(Y)$$
が成り立つことです。$\Delta=\mathrm{Tr}[PX]$ は線形汎関数です。

| | 線形汎関数($\Delta=\mathrm{Tr}[PX]$) | ノルム($\lVert X\rVert_1$) |
|---|---|---|
| 符号 | 正にも負にもなる | 常に 0 以上 |
| $X\to-X$ | $f(-X)=-f(X)$(符号が反転) | $\lVert -X\rVert=\lVert X\rVert$(変わらない) |
| 何を拾うか | $P$ の「方向」のずれだけ。$P$ と関係ない方向のずれには 0 を返す | どの方向のずれも合計する |
| $X\neq0$ でも 0 になるか | なりうる | ならない(性質 1) |

$1-F_A$ はどちらでもありません。そもそも $1-F_A$ は差 $X$ だけでは決まらず、$\rho_A$ と $\sigma_A$ のそれぞれに依存します(2.2 の式で、分母に $p_k$ が入っていることに対応します)。$X$ の 1 次式でもないので線形汎関数ではなく、$X$ の大きさを測るノルムでもありません。2.2 で見るように、$X$ が小さいとき $1-F_A$ は $X$ の 2 次から始まります。

---

## 1. 第3.3.2節 トレース距離による期待値誤差の最良の上界

### 1.1 この節の主張

1. どんなパウリ文字列 $P$ に対しても $\lvert\Delta\rvert\le 2D_A$(式(3.2))。
2. 「$P$ の固有値が $\pm1$」という情報だけを使う限り、これより厳しい上界は作れない(だから「最良」)。
3. 切断 MPS のオンサイト $Z_\uparrow Z_\downarrow$ では、等号 $\lvert\Delta\rvert=2D_A$ が理論的に成り立つ。図3.3(c) で点が直線にぴったり乗るのはそのため。
4. UHF の点は直線より下にある。UHF の状態と目標状態のずれの大部分は、$\Delta$ に効かない成分にあるため。

### 1.2 不等式 $\lvert\Delta\rvert\le2D_A$ の証明(Hölder の不等式を使わない版)

論文では Hölder の不等式(N.6)で一言で済ませていますが、固有値分解を使えば手で確かめられます。

**準備.** $X=\rho_A-\sigma_A$ はエルミート行列なので、固有値 $\lambda_k$(実数)と正規直交な固有ベクトル $\lvert k\rangle$ で
$$X=\sum_k\lambda_k\lvert k\rangle\langle k\rvert$$
と書けます。トレースノルムは $\lVert X\rVert_1=\sum_k\lvert\lambda_k\rvert$ であり、$D_A=\tfrac12\lVert X\rVert_1$ です。

**計算.**
$$\Delta=\mathrm{Tr}[PX]=\sum_k\lambda_k\langle k\vert P\vert k\rangle .$$
$P$ の固有値は $\pm1$ なので、N.4 より、どんな単位ベクトルについても $-1\le\langle k\vert P\vert k\rangle\le1$ です。したがって
$$\lvert\Delta\rvert\le\sum_k\lvert\lambda_k\rvert\,\lvert\langle k\vert P\vert k\rangle\rvert\le\sum_k\lvert\lambda_k\rvert=\lVert X\rVert_1=2D_A .$$

**等号の条件.** 2 つ目の「$\le$」が等号になるには、各 $k$ で $\langle k\vert P\vert k\rangle=\mathrm{sign}(\lambda_k)$、つまり「$X$ の固有値が正の方向では $P=+1$、負の方向では $P=-1$」である必要があります。論文の「$P$ の固有値の符号の配置が $\rho_A-\sigma_A$ の固有値の符号の配置と一致するとき」はこの意味です。

**なぜ「2」が付くのか.** $\rho_A$ と $\sigma_A$ はどちらもトレース 1 なので $\mathrm{Tr}X=\sum_k\lambda_k=0$ です。正の固有値の和を $D_A$ とすると、負の固有値の和は $-D_A$ になり、$\lVert X\rVert_1=2D_A$ となります。

### 1.3 なぜ「最良」なのか

上の等号条件を逆に読むと、$O\equiv\sum_k\mathrm{sign}(\lambda_k)\lvert k\rangle\langle k\rvert$ という観測量は、固有値が $\pm1$ で、しかも $\mathrm{Tr}[OX]=2D_A$ を満たします。つまり、**「固有値が $\pm1$」という条件を満たす観測量の中には、上界にちょうど届くものが必ずある**ので、上界をこれ以上小さくすることはできません(論文の「双対ノルム」の一文は、このことを言っています。N.6 を参照)。

ただし、その $O$ がパウリ文字列になっているとは限りません。$P$ が具体的なパウリ文字列のときに等号が成り立つかは、$X$ の形によります。次の 1.4 は、等号が成り立つ例です。

### 1.4 オンサイト $Z_\uparrow Z_\downarrow$ で等号が厳密に成り立つ理由

部分系 $A$ はサイト $i$ の 2 量子ビット($i\uparrow$ と $i\downarrow$)です。順を追って見ます。

**(1) 4 つの状態と $Z_\uparrow Z_\downarrow$ の値.** $Z=1-2n$(第2.2節)なので、電子がいれば $Z=-1$、いなければ $Z=+1$ です。

| 状態 | $n_\uparrow$ | $n_\downarrow$ | $Z_\uparrow Z_\downarrow$ | 確率 |
|---|---|---|---|---|
| 空 | 0 | 0 | $(+1)(+1)=+1$ | $d$ |
| $\uparrow$ だけ | 1 | 0 | $(-1)(+1)=-1$ | $\tfrac12-d$ |
| $\downarrow$ だけ | 0 | 1 | $(+1)(-1)=-1$ | $\tfrac12-d$ |
| 二重占有 | 1 | 1 | $(-1)(-1)=+1$ | $d$ |

つまり $Z_\uparrow Z_\downarrow=\mathrm{diag}(+1,-1,-1,+1)$ です。

**(2) なぜ $\rho_A$ は対角行列なのか.** 目標状態は全電子数と全 $S^z$ が決まった状態です。このとき縮約密度行列は「そのサイトの電子数とスピン $z$ 成分」が違う状態どうしを結ぶ成分(非対角成分)をもちません。上の 4 状態は (電子数, $S^z$) がそれぞれ $(0,0)$、$(1,+\tfrac12)$、$(1,-\tfrac12)$、$(2,0)$ とすべて異なるので、非対角成分はすべて 0 です。

**(3) なぜ確率が $d,\ \tfrac12-d,\ \tfrac12-d,\ d$ になるのか.** 付録 A より、半充填の 1 次元鎖では各スピンの電子数が $\langle n_{i\uparrow}\rangle=\langle n_{i\downarrow}\rangle=\tfrac12$ です。二重占有の確率を $d$ とすると、

- $\langle n_\uparrow\rangle=P(\uparrow\text{だけ})+d=\tfrac12$ なので、$P(\uparrow\text{だけ})=\tfrac12-d$。$\downarrow$ も同じ。
- 確率の和が 1 なので、$P(\text{空})=1-d-2(\tfrac12-d)=d$。

これで $\rho_A=\mathrm{diag}(d,\tfrac12-d,\tfrac12-d,d)$(式(3.4))が得られます。**$\rho_A$ はパラメータ $d$ 1 つで決まります。**

**(4) 差の行列.** 切断 MPS も同じ性質(粒子数と $S^z$ の保存、$\langle n_{i\sigma}\rangle=\tfrac12$)をもつので、$\sigma_A=\mathrm{diag}(d',\tfrac12-d',\tfrac12-d',d')$ です。$u\equiv d-d'$ とおくと
$$X=\rho_A-\sigma_A=\mathrm{diag}(u,\,-u,\,-u,\,u).$$

**(5) 両辺を計算する.**
$$\Delta=\mathrm{Tr}[Z_\uparrow Z_\downarrow X]=u+u+u+u=4u,\qquad 2D_A=\lVert X\rVert_1=4\lvert u\rvert .$$
よって $\lvert\Delta\rvert=2D_A$(式(3.5))です。1.2 の言葉で言えば、$X$ の符号の並び $(+,-,-,+)$(または $u<0$ なら全部逆)が、$Z_\uparrow Z_\downarrow$ の符号の並び $(+1,-1,-1,+1)$ とそろっているからです。

**データとの照合.** 切断 MPS の $2D_A>10^{-9}$ の 399 点すべてで、比 $\lvert\Delta\rvert/(2D_A)$ は小数点以下 4 桁まで 1 に一致しました。図3.3(c) で $10^{-9}$ から $1$ まで 9 桁にわたって点が直線に乗っているのは、この等号のためです。

**隣接 $Z_\uparrow Z_\uparrow$ について.** 切断 MPS の $2D_A>10^{-6}$ の 361 点すべてで比が $0.99$ を超えますが、こちらは理論的に保証されたものではありません。部分系 $A$ は $i\uparrow$ と $j\uparrow$ の 2 量子ビットで、隣のサイトへのホッピング($i\uparrow$ の電子が $j\uparrow$ へ移る)は電子数も $S^z$ も変えないので、(2) の議論が使えず、$\rho_A$ に非対角成分が残りえます。比がほぼ 1 になる理由は、論文では解析していません。聞かれたら「経験的にそうなっている」と答えるのが正確です。

### 1.5 UHF の点が直線より下にある理由

UHF は副格子ごとにスピンの向きを選んだ状態で、$\langle S^z_i\rangle=\pm m\neq0$ です。すると $\sigma_A$ では「$\uparrow$ だけ」と「$\downarrow$ だけ」の確率が等しくなくなります。

**【補足計算】** そのずれを $s$ として $\sigma_A=\mathrm{diag}(d',\tfrac12-d'+s,\tfrac12-d'-s,d')$ と書くと(UHF でも $\langle n_i\rangle=1$ は保たれます)、
$$X=\mathrm{diag}(u,\,-u-s,\,-u+s,\,u).$$
$$\Delta=u+(u+s)+(u-s)+u=4u\quad(s\text{ は打ち消し合って消える})$$
$$2D_A=2\lvert u\rvert+\lvert u+s\rvert+\lvert u-s\rvert\ \ge 4\lvert u\rvert .$$
スピンの偏り $s$ はトレース距離を大きくしますが、$Z_\uparrow Z_\downarrow$ の期待値誤差には効きません。$\lvert s\rvert\gg\lvert u\rvert$ なら $\lvert\Delta\rvert/(2D_A)\approx2\lvert u\rvert/\lvert s\rvert$ です。

例えば $L=16$、$U=12$ の開放端鎖の中央のサイトでは、$s\approx m\approx0.486$、$u$ は二重占有率の誤差で $0.0042$ なので、比は $2\times0.0042/0.486\approx0.017$ です。56 系全体の中央値は $0.029$ です($U$ によって変わり、$U=12$ の 14 系だけなら $0.017$)。

### 1.6 この節から持ち帰ること

- $2D_A$ は部分系 $A$ のすべての観測量に共通の上界。$\lvert\Delta\rvert\le2D_A$ が常に成り立つ。
- ただし上界にすぎない。等号になるかは、$X$ の符号の並びと観測量の符号の並びがそろうかで決まる。
- UHF のように「観測量に効かない方向」に大きくずれている状態では、$D_A$ は $\lvert\Delta\rvert$ を大きく見積もりすぎる。

---

## 2. 第3.3.3節 局所的な忠実度の限界

### 2.1 図3.3(b) で見えていること

- 切断 MPS の点は 1 本の曲線のまわりに並ぶが、両対数グラフでの傾きは 1 ではなく約 $1/2$(当てはめで $0.45$)。
- UHF の点(オレンジ)は、その曲線より 1〜2 桁下にある。

### 2.2 傾きが $1/2$ になる理由:$1-F_A$ は差の 2 次、$\Delta$ は差の 1 次

**【補足計算】** 1.4 のように $\rho_A$ と $\sigma_A$ がどちらも対角行列の場合で確かめます。対角成分(確率)を $p_k$ と $q_k=p_k-\delta_k$ とすると、可換な行列どうしの忠実度は
$$F_A=\Bigl(\sum_k\sqrt{p_kq_k}\Bigr)^2$$
です。$\delta_k$ が小さいとして展開すると、$\sqrt{p_k(p_k-\delta_k)}=p_k\sqrt{1-\delta_k/p_k}\approx p_k-\tfrac{\delta_k}2-\tfrac{\delta_k^2}{8p_k}$ です。$\sum_kp_k=1$、$\sum_k\delta_k=0$ を使うと
$$1-F_A\approx\frac14\sum_k\frac{\delta_k^2}{p_k}.$$
**1 次の項が消えて、2 次の項が最初に残ります。** 一方、$\Delta=\sum_kP_{kk}\delta_k$ は $\delta$ の 1 次です。したがって、差の大きさを $\delta$ とすると
$$1-F_A\propto\delta^2,\qquad\lvert\Delta\rvert\propto\delta\quad\Longrightarrow\quad\lvert\Delta\rvert\propto\sqrt{1-F_A}.$$
両対数グラフでの傾きが $1/2$ になるのはこのためです。

オンサイト $Z_\uparrow Z_\downarrow$ に当てはめると、$\delta=(u,-u,-u,u)$、$p=(d,\tfrac12-d,\tfrac12-d,d)$ なので
$$1-F_A\approx\frac{u^2}{2}\Bigl(\frac1d+\frac1{1/2-d}\Bigr),\qquad\lvert\Delta\rvert=4\lvert u\rvert .$$
比例係数に $d$ が入るので、$U$ が違う系(つまり $d$ が違う系)では点が少しずつずれます。図3.3(b) の点が 1 本の線ではなく帯状に並ぶ一因と考えられます(論文では調べていません)。

### 2.3 $\lvert\Delta\rvert/(1-F_A)$ が何桁も変わる理由

$\lvert\Delta\rvert\propto\sqrt{1-F_A}$ なら、$\lvert\Delta\rvert/(1-F_A)\propto1/\sqrt{1-F_A}$ です。比は一定にならず、$1-F_A$ が小さい(近似参照状態が正確な)点ほど大きくなります。これに 2.2 の $d$ による系ごとのずれと、2.4 の UHF の外れが加わって、比は大きく変わります。論文の「オンサイトで約 6 桁、隣接で約 4 桁」($1-F_A>10^{-7}$ の範囲)はデータから数えた値で、この資料ではその内訳までは分解していません。

これが意味するのは、**「$F_A$ がいくつなら $\Delta$ がいくつ」という比例関係がない**ということです。

### 2.4 UHF が曲線から外れる理由

1.5 と同じく、UHF のずれの大部分はスピンの偏り $s$ です。**【補足計算】** 2.2 の式に $\delta=(u,-u-s,-u+s,u)$ を入れると
$$1-F_A\approx\frac14\Bigl[\frac{2u^2}{d}+\frac{2(u^2+s^2)}{1/2-d}\Bigr].$$
$s$ は $1-F_A$ を大きくしますが、$\Delta=4u$ は変えません。そのため、UHF は「$F_A$ は低いのに $\lvert\Delta\rvert$ は小さい」点になります。

つまり、局所的な忠実度は、差がどの成分に生じているかを区別できません。3 つの量の違いは、次の表のように整理できます。

| 量 | $X=\rho_A-\sigma_A$ との関係 | 性質 |
|---|---|---|
| $\Delta=\mathrm{Tr}[PX]$ | **線形汎関数**($X$ の 1 次式) | 観測量 $P$ の方向のずれだけを拾う |
| $2D_A=\lVert X\rVert_1$ | **ノルム** | すべての方向のずれを合計する。$\lvert\Delta\rvert$ の上界になる |
| $1-F_A$ | どちらでもない($X$ の 2 次から始まる非線形な量) | すべての方向のずれを拾う。$D_A\le\sqrt{1-F_A}$ より $\lvert\Delta\rvert\le2\sqrt{1-F_A}$ という上界は出る(式(3.3))が、$2D_A$ より緩い。$\Delta$ との比例関係はない |

### 2.5 忠実度による上界(式(3.3))の使い方と限界

1.2 の上界に、上の不等式と「部分系だけを見ると忠実度は下がらない($F_A\ge F$)」ことを合わせると、式(3.3) になります。
$$\lvert\Delta\rvert\le2D_A\le2\sqrt{1-F_A}\le2\sqrt{1-F}$$

- **使える場合**:$F>1-x^2/4$ なら $2\sqrt{1-F}<\lvert x\rvert$ です。したがって $\lvert\Delta\rvert<\lvert x\rvert$ となり、必ず $G>1$ です。系全体の忠実度が十分に高ければ、必ず得をします。
- **限界**:これは十分条件で、必要条件ではありません。$L=128$、$\chi_p=2$ では $F=4.7\times10^{-10}$ で、上界は $2.0$ です。$\lvert\Delta\rvert$ はもともと 2 を超えないので、何も制限していません。それでも実際のオンサイトの $\lvert\Delta\rvert$ は $0.40$ で、分散は減ります。
- 図3.3(a)(b) の破線がこの上界です。切断 MPS では、$F$ による上界は実際の $\lvert\Delta\rvert$ の約 70 倍(中央値)と、とても緩くなっています。

### 2.6 具体例($L=16$、$U=4$ の鎖のサイト 2)

| 近似参照状態 | $F_A$ | オンサイト $Z_\uparrow Z_\downarrow$ の $G$ |
|---|---|---|
| UHF | $0.700$(低い) | $48.6$ |
| 切断 MPS $\chi_p=2$ | $0.802$(高い) | $2.25$ |

$F_A$ の大小と $G$ の大小が逆になっています。UHF のずれはスピンの向き($s$)に集中していて、$Z_\uparrow Z_\downarrow$ の $\Delta$ には効かないからです。第3.2節の図3.2で見た「$F$ の大小と $\Delta$ の大小が逆になる」ことが、部分系 $A$ に縮約した $F_A$ でも起こる、という例です。

---

## 3. 第3.4節の導入:同じ $D_A$ でも $G$ は観測量ごとに違う

$D_A$ や $F_A$ は「部分系 $A$ を決めれば 1 つの値」です。ところが同じ部分系(サイト $i$ の 2 量子ビット)にもパウリ文字列は 15 個あります。$\chi=4$ の切断 MPS での例は次のとおりです。

| 観測量 | $G$ | 理由 |
|---|---|---|
| オンサイト $Z_\uparrow Z_\downarrow$ | $43.8$ | $\lvert x\rvert$ が大きく上限値も大きい |
| 二重占有率 | $26.9$ | 4 項の和(第3.4.2節) |
| $n_i$ | $1.00$ | 期待値が $x=0$($n_i-1$ として)、かつ $\Delta=0$ |
| $S^z_i$ | $1.00$ | 期待値が $x=0$、かつ $\Delta=0$ |

**$x=0$ だと $G\le1$ になる理由.** 式(2.11) に $x=0$ を入れると、分子は $v_s$ だけになります。
$$G=\frac{v_s}{(3^{\lvert A\rvert}-1)\Delta^2+v_s}\le1 .$$
標準の classical shadow 法の分散には、もともと「期待値の大きさに比例する部分」がないので、CRM 法で引き算しても減らす相手がありません。$\Delta=0$ なら $G=1$(得も損もしない)、$\Delta\neq0$ なら $G<1$(損)です。この事実は 4.3 の UHF の $Z_\uparrow$ で効いてきます。

結論:**$D_A$ は全観測量に共通の上界を与えるだけで、個々の $G$ を決めるのは $\Delta$ そのもの**です。

---

## 4. 第3.4.1節 電荷に関する観測量とスピンに関する観測量の比較

### 4.1 図3.4の読み方

- 横軸:相互作用 $U/t$($2,4,8,12$)。
- 縦軸:分散低減率 $G$(対数目盛)。各 $U$ について、56 系のうち 14 系の**中央値**(外れ値に引きずられないため。README_basics 1.6)。
- (a) オンサイト $Z_\uparrow Z_\downarrow$ = 電荷に関する観測量。$\langle Z_\uparrow Z_\downarrow\rangle=4d-1$ なので二重占有率 $d$ と 1 対 1 に対応する(式(2.5) の下)。
- (b) 隣接 $Z_\uparrow Z_\uparrow$ = スピンに関する観測量。
- 点線:上限値 $G_{\max}$。水平の実線:$G=1$(これより下は CRM 法の方が損)。
- (a) では UHF(青)と UHF-sym(橙)が重なっている。$Z_\uparrow Z_\downarrow$ はスピン回転で変わらないので、回転平均しても期待値が同じだから。

### 4.2 図から読み取ること

| | (a) 電荷 $Z_\uparrow Z_\downarrow$ | (b) スピン $Z_\uparrow Z_\uparrow$ |
|---|---|---|
| UHF | $U$ とともに増え、$U\ge4$ で上限値の約 8 割以上($U=12$ で $470$、上限値 $558$) | $U\ge8$ で $2$ 未満。56 系中 9 系で $G<0.99$(損) |
| 切断 MPS $\chi=4$ | $U\ge4$ で UHF を下回る | $U\ge8$ で上限値の 8 割以上 |

**同じ状態でも観測量で 2 桁以上違い、しかも得意な観測量が近似参照状態によって逆になる**のが要点です。

### 4.3 UHF が電荷の観測量で強い理由

論文の段落「電荷に関する観測量で平均場近似の精度が高い理由」を、4 段階に分けて読みます。

**段階 1:真の二重占有率.** $U\gg t$ では、二重占有はホッピングの 2 次摂動でしか生じません。式(2.3) を 1 次元(隣が 2 サイト、$\tfrac12\sum_j$ がボンド 1 本分)に当てはめると
$$d_{\text{真}}\approx\frac{4t^2}{U^2}\Bigl(\frac14-\langle\mathbf S_i\cdot\mathbf S_j\rangle\Bigr).$$
$\tfrac14-\langle\mathbf S_i\cdot\mathbf S_j\rangle$ は隣どうしが一重項を作っている度合いです(一重項なら $\langle\mathbf S_i\cdot\mathbf S_j\rangle=-\tfrac34$ で $1$、平行スピンなら $\tfrac14$ で $0$)。直観的には次のとおりです。1 つのサイトの上の二重占有 $\uparrow\downarrow$ はスピンの一重項なので、ホッピングで二重占有の状態に移れるのは、隣どうしのスピンが一重項を作っている成分だけです。平行スピンでは、パウリの排他律により飛び移れません。無限 Heisenberg 鎖の値 $\langle\mathbf S_i\cdot\mathbf S_j\rangle=\tfrac14-\ln2$ を使うと、括弧の中は $\ln2=0.693$ です。

**段階 2:UHF の二重占有率.** UHF の状態は「$\uparrow$ 電子の Slater 行列式」と「$\downarrow$ 電子の Slater 行列式」の積なので、$\uparrow$ と $\downarrow$ は独立です。したがって $d_{\text{UHF}}=\langle n_{i\uparrow}\rangle\langle n_{i\downarrow}\rangle=(\tfrac12+m)(\tfrac12-m)=\tfrac14-m^2$ です。

**【補足】** 論文の「$m\approx\tfrac12-\tfrac{2t^2}{U^2}$」の直観的な出し方:A 副格子の $\uparrow$ 電子から見ると、隣の B サイトには $\downarrow$ 電子がほぼ 1 個いるので、そこへ移るとエネルギーが約 $U$ 上がります。そのため、隣の各サイトへしみ出す確率は $(t/U)^2$ 程度で、1 次元では隣が 2 つあるので合計 $2t^2/U^2$ です。$\langle n_{i\uparrow}\rangle\approx1-\tfrac{2t^2}{U^2}$、$\langle n_{i\downarrow}\rangle\approx\tfrac{2t^2}{U^2}$ より、$m=\tfrac12(\langle n_\uparrow\rangle-\langle n_\downarrow\rangle)\approx\tfrac12-\tfrac{2t^2}{U^2}$、$d_{\text{UHF}}\approx\tfrac{2t^2}{U^2}$ となります。

これを段階 1 の形に書くと $d_{\text{UHF}}\approx\frac{4t^2}{U^2}(\tfrac14+\tfrac14)$ で、括弧の中は「古典的な反平行スピン $\lvert\uparrow\downarrow\rangle$」の $\tfrac14-\langle\mathbf S_i\cdot\mathbf S_j\rangle=\tfrac14-(-\tfrac14)=\tfrac12$ です。UHF は、隣どうしが本物の一重項ではなく古典的な反平行の配置になっている、と見なしていることになります。

**段階 3:二重占有率そのものの相対誤差は縮まない.**
$$\frac{d_{\text{UHF}}}{d_{\text{真}}}=\frac{1/2}{\ln 2}=0.72\quad\Rightarrow\quad\delta=-0.28 .$$
$U$ を大きくしても、UHF の二重占有率は常に 28% 小さいままです。

**段階 4:ところが $Z_\uparrow Z_\downarrow$ の相対誤差は縮む(ここが鍵).** $G$ を決めるのは $d$ の相対誤差ではなく、観測量 $Z_\uparrow Z_\downarrow=4d-1$ の相対誤差 $\varepsilon$ です。
$$\varepsilon=\frac{\lvert x-y\rvert}{\lvert x\rvert}=\frac{4\lvert d_{\text{真}}-d_{\text{UHF}}\rvert}{\lvert4d_{\text{真}}-1\rvert}\approx4d_{\text{真}}\lvert\delta\rvert\approx3.1\Bigl(\frac tU\Bigr)^2 .$$
分母の $\lvert4d-1\rvert$ は $d\to0$ で $1$ に近づきますが、分子は $d$ に比例して $0$ に近づきます。**「小さい量 $d$ の 28% の誤差」は、大きさ約 1 の量 $x=4d-1$ から見ると小さな誤差**だからです。数値例:$U=12$ で $d_{\text{真}}\approx0.018$ なら、$x\approx-0.93$ に対して誤差は $4\times0.018\times0.28\approx0.02$ です。

| $U$ | 漸近形 $3.1(t/U)^2$ | 1 次元系の $\lvert\varepsilon\rvert$ の中央値 |
|---|---|---|
| 8 | 0.048 | 0.033 |
| 12 | 0.022 | 0.018 |

同じ桁で一致しています(ただし $U$ は 4 点しかないので、$(t/U)^2$ の冪を当てはめて確かめたわけではありません)。

**段階 5:上限値も $U$ とともに大きくなる.** $G_{\max}\propto x^2/(1-x^2)$ で、$1-x^2=(1-x)(1+x)=(2-4d)(4d)\approx8d\propto(t/U)^2$ です。$\lvert x\rvert\to1$ に近づくほど上限値は発散します(式(2.12))。

**まとめると**、式(2.13) $1/G\simeq\varepsilon^2+1/G_{\max}$ の 2 つの項がどちらも $U$ とともに小さくなるので、$G$ が増えます。**【補足計算】** $U=12$ の中央値 $\varepsilon=0.018$、$G_{\max}=558$ を入れると、$1/G\approx0.00032+0.0018=0.0021$、$G\approx470$ となり、図の $470$ とほぼ合います(中央値どうしを組み合わせた目安です)。上限値の項の方が大きいので、UHF はほぼ上限値に張り付いています。

### 4.4 UHF がスピンの観測量で弱い理由(2 つの要因)

**要因 1:スピンの向きを選んでいる(回転平均で消える).** 有限系の真の基底状態は一重項で、$\langle S^z_i\rangle=0$ です。UHF は $\langle S^z_i\rangle=\pm m$ をもちます。

- 単一サイト $Z_{i\uparrow}=1-n_i-2S^z_i$ では、真の値 $x=0$、UHF の値 $y=\mp2m$ です。3 節で見たとおり、$x=0$ なら $\Delta\neq0$ で必ず $G<1$ です。**【補足計算】** $\lvert A\rvert=1$、$n_m=100$ で $v_s=3/100$、$\lvert\Delta\rvert=2m\approx0.9$ を入れると $G=0.03/(2\times0.81+0.03)\approx0.02$ となり、表3.1 の $0.02$ と合います。
- 隣接 $Z_\uparrow Z_\uparrow$ でも同じ偏りが効きます。**【補足計算・目安】** 真の値は、電荷のゆらぎの寄与を無視すると $x\approx4\langle S^z_iS^z_j\rangle=\tfrac43\langle\mathbf S_i\cdot\mathbf S_j\rangle\approx\tfrac43(-0.443)=-0.59$ です。UHF では $y\approx(-2m)(+2m)\approx-1$ なので、$\Delta\approx0.41$ です。式(2.11) に入れると $G\approx(8\times0.35+0.06)/(8\times0.17+0.06)\approx2$ となり、図3.4(b) の $U\ge8$ の値($1.8$〜$1.9$)と同じ程度です。

**要因 2:量子的な一重項相関を再現しない(回転平均では消えない).** UHF-sym はスピン回転について平均した状態なので、要因 1 はなくなります($\overline{\langle S^z_i\rangle}=0$)。実際、隣接 $Z_\uparrow Z_\uparrow$ で損をする系は 9 から 0 に減ります。しかし式(2.20) が示すとおり、回転平均後の期待値は $\tfrac43\langle\mathbf S_i\cdot\mathbf S_j\rangle$ で決まり、**回転平均は $\langle\mathbf S_i\cdot\mathbf S_j\rangle$ そのものを変えません**。UHF の $\langle\mathbf S_i\cdot\mathbf S_j\rangle$ は古典的な値 $-\tfrac14$ に近く、真の値 $-0.443$ との差(量子的な一重項相関の分)は残ります。

**【補足計算・目安】** $y\approx\tfrac43(-0.25)=-0.33$、$x\approx-0.59$ とすると $\Delta\approx-0.26$、$G\approx2.84/(8\times0.066+0.06)\approx5$ です。論文の UHF-sym の値 $6.0$($U=12$、上限値 $41.0$)と同じ程度で、上限値には遠く届きません。

段階 1 との対応に注意してください。**電荷の観測量でも UHF は一重項相関を再現していません(28% の誤差)。それでも電荷側で強いのは、その誤差が $(t/U)^2$ の小ささで薄められるからです。スピン側では一重項相関の誤差がそのまま $x$ の $O(1)$ の誤差になります。**

### 4.5 MPS について(論文の記述と、その背景)

- **変分 MPS($\chi=8$)**:オンサイト $Z_\uparrow Z_\downarrow$ では $U\ge4$ で上限値に一致し、隣接 $Z_\uparrow Z_\uparrow$ でも $U$ とともに増えます。ところが単一サイト $Z_\uparrow$ では $G=0.57$ で、14 系中 12 系で損をします(表3.1)。論文本文では理由まで書いていません。単一サイト $Z_\uparrow$ の真の値は 0 なので、$G<1$ は $\langle S^z_i\rangle\neq0$、つまり UHF と同じくスピンの向きに偏りがあることを意味します(1.5、3 節)。ただし偏りの大きさは系によって違います。
- **切断 MPS($\chi=4$)**:電荷の観測量で UHF に負ける理由も本文にはありません。削除前の原稿の説明は「切断 MPS は Schmidt 係数の大きいスピンの成分だけを残し、電子が隣へ移った成分(電荷ゆらぎ、重み 1.7%)を捨てる。二重占有はまさにその電荷ゆらぎから生じる」というものでした。

これらは指導教員の判断で本文から削除した部分です。質問されたときの背景知識として持っておくとよい、という位置づけです。

---

## 5. 第3.4.2節 和の観測量:各項の期待値誤差

### 5.1 何が起きているか

二重占有率は 4 つのパウリ文字列の和として測ります(式(2.5))。
$$n_{i\uparrow}n_{i\downarrow}=\tfrac14\bigl(1-Z_{i\uparrow}-Z_{i\downarrow}+Z_{i\uparrow}Z_{i\downarrow}\bigr).$$

表3.1($U=12$、中央値):

| 観測量 | UHF | UHF-sym | 変分 MPS $\chi=8$ |
|---|---|---|---|
| 単一サイト $Z_\uparrow$ | 0.02 | 1.00 | 0.57 |
| 二重占有率(4 項の和) | **1.81** | **124** | 70.2 |

UHF の二重占有率は、和としての期待値誤差は小さいのに、$G$ は $1.81$ しかありません。$Z_\uparrow Z_\downarrow$ 単独の $470$ と比べて 2 桁以上小さい値です。

### 5.2 なぜ和の誤差ではなく各項の誤差が効くのか

UHF の A サイトでは $\langle Z_\uparrow\rangle=-2m$、$\langle Z_\downarrow\rangle=+2m$ です。真の値はどちらも 0 なので、
$$\Delta_\uparrow=+2m,\qquad\Delta_\downarrow=-2m .$$
和 $-\tfrac14(Z_\uparrow+Z_\downarrow)$ の期待値誤差では $-\tfrac14(2m-2m)=0$ と打ち消し合います。それでも分散では打ち消し合いません。

**直観.** 各設定で選ばれる測定基底はランダムです。$Z_\uparrow$ の項が推定に使われるのは $i\uparrow$ の基底が $Z$ になった設定(確率 $1/3$)、$Z_\downarrow$ の項が使われるのは $i\downarrow$ の基底が $Z$ になった設定(これも独立に確率 $1/3$)です。CRM 法の推定値は、基底が当たった項について「$3\times$(測定値 $-$ 近似参照状態の値)」を足すので、当たった項の $\Delta$ の分だけ推定値が跳ねます。**$Z_\uparrow$ だけが当たる設定と $Z_\downarrow$ だけが当たる設定が別々に起こるので、逆符号の誤差は設定ごとには打ち消し合わず、設定ごとのばらつきとして残ります。** 平均をとって初めて打ち消し合うので、期待値(不偏性)には問題はありませんが、分散は大きくなります。README_basics 4.4 も参照してください。

**式で見ると.** 命題 2.1 の式(2.16) の第 2 項 $\Delta_k\Delta_l$ がこの効果です。**【補足計算】** 3 つの項 $Z_\uparrow$、$Z_\downarrow$、$Z_\uparrow Z_\downarrow$(係数 $-\tfrac14,-\tfrac14,+\tfrac14$)の誤差を $a,b,e$ とします。式(2.16) の $\Delta$ を含む部分を書き出すと(係数 $3^{\lvert A_k\cap A_l\rvert}$ は、同じ項どうしなら $3^{\lvert A_k\rvert}$、$Z_\uparrow$ と $Z_\downarrow$ は重なりがないので $3^0=1$、$Z_\uparrow$ と $Z_\uparrow Z_\downarrow$ は 1 量子ビットで重なるので $3^1$)
$$\frac1{16}\bigl[3a^2+3b^2+9e^2+2ab-6ae-6be\bigr]-\Bigl(\frac{-a-b+e}{4}\Bigr)^2 .$$
UHF の $b=-a$ を入れると、$e$ を含む交差項は消え、
$$=\frac{a^2}{4}+\frac{e^2}{2}.$$
和の期待値では消えていた $a$ が、$a^2/4$ として分散に残ります。$a=2m\approx0.9$〜$0.97$ なら約 $0.2$ です。標準の方法の対応する部分は($x_\uparrow=x_\downarrow=0$、$x_{ZZ}\approx-0.93$ として)$x_{ZZ}^2/2\approx0.43$ なので、ショットノイズ(約 $0.005$)を足しても $G\approx0.45/0.24\approx1.9$ 程度にしかなりません。表3.1 の $1.81$ と同じ程度です。

**UHF-sym で 124 に回復する理由.** 回転平均で $\langle Z_\uparrow\rangle=\langle Z_\downarrow\rangle=0$ となり、$a=b=0$ です。残るのは小さな $e$(4.3 で見た $Z_\uparrow Z_\downarrow$ の小さな誤差)だけなので、$G$ はショットノイズで決まる値まで大きくなります。

### 5.3 持ち帰ること

和の観測量では、**和の期待値が正しいだけでは不十分で、各項の期待値が正しい必要がある**。近似参照状態を選ぶときは、測りたい量そのものではなく、実際に測るパウリ文字列の 1 つ 1 つについて誤差を考える必要があります。

---

## 6. 第3.4.3節 まとめを 1 枚の図式で

```
近似参照状態のずれ X = ρ_A − σ_A は、いくつかの「成分」に分かれる
  ├─ 二重占有(電荷)の成分 u     → Z↑Z↓ の Δ に効く
  ├─ スピンの向きの偏り s        → Z↑, Z↑Z↑ の Δ に効く(Z↑Z↓ には効かない)
  └─ 隣接ボンドの一重項相関の不足 → Z↑Z↑ の Δ に効く

UHF      : u は小さい(t/U)^2 / s は大きい / 一重項相関も不足
UHF-sym  : u は小さい / s = 0       / 一重項相関の不足は残る
切断 MPS : スピンの成分を残し、電荷ゆらぎを捨てる(削除前原稿の説明)

D_A, F_A : すべての成分をまとめて数える → どの観測量に効くかを区別できない
G        : 測る観測量の Δ だけで決まる
```

論文の最後の一文「観測量が作用する部分系で近似参照状態がどの成分を正確に再現し、どの成分に誤差をもつかによって説明される」は、この図式のことです。

---

## 7. 自分で説明できるか確かめる項目(答えは書いていません)

1. $\lvert\Delta\rvert\le2D_A$ を、固有値分解を使って 3 行で示せるか。
2. オンサイト $Z_\uparrow Z_\downarrow$ で等号が成り立つための条件を 2 つ(縮約密度行列が対角であること、空と二重占有の確率が等しいこと)挙げ、それぞれの理由を言えるか。
3. UHF の点が図3.3(c) の直線より下にある理由を、「$\Delta$ に効かない成分」という言葉を使って言えるか。
4. 図3.3(b) の傾きが $1/2$ になる理由を言えるか。
5. UHF の二重占有率の相対誤差は 28% のままなのに、$Z_\uparrow Z_\downarrow$ の $G$ が大きくなるのはなぜか。
6. UHF-sym で解消されるスピン側の要因と、解消されない要因はそれぞれ何か。
7. 二重占有率を 4 項の和として測ると UHF の $G$ が 1.81 まで下がるのはなぜか。
