# Verlinde 的三道平面长方网格猜想：两项成立，重复直线加强的精确修正

**出处与口径。** Lander K. M. Verlinde，TU Delft 2024 硕士论文 *Polynomial Methods for Grid Covering Problems: Why Curves Beat Lines*，[原文 Conjectures 1–3（末章重述）](https://repository.tudelft.nl/file/File_84835409-4d57-41ea-853e-318cdce06d8b#page=67)，[重复因子的原叙述及推测依据](https://repository.tudelft.nl/file/File_84835409-4d57-41ea-853e-318cdce06d8b#page=62)。其中 C1 是 $k=3,m<n$ 的带因子构造，C2 要求在 $m\le n-k+2,k\le n$ 时既达 Ball–Serra 次数又含指定因子，C3 在 $m>n-k+2$ 时给另一分段次数**上界**。这里不把否定 C2 的因子条件误报成其次数下界有错，也不把 C3 上界声称为恒等式。定理不要求每条线属于多项式的一次因子，除非明确注明。只做数学研究和查重，没有向作者投稿或联系。未确立历史优先权。

设域 $K$ 上的两组不同元素 $S_1,S_2$ 均含0，大小 $n\ge m\ge2$，$N=n-1,M=m-1$。令 $p_k$ 为在 $(0,0)$ 非零、在其余全网格点均至少 $k$ 重的多项式的最小总次数。重数指属于相应极大理想的 $k$ 次方，任意特征均有意义。归一化
\[
 X(x)=\prod_{s\in S_1\setminus\{0\}}(1-x/s),\quad
 Y(y)=\prod_{t\in S_2\setminus\{0\}}(1-y/t).
\]

## 定理一：无因子要求的分段次数上界

对每个 $k\ge1$，
\[
 p_k\ \le\ kN+M+\max\{0,k-2-(N-M)\}.                       \tag{1}
\]
当 $N-M\ge k-2$ 时恰 $p_k=kN+M$，由已知 [Ball–Serra Punctured Combinatorial Nullstellensatz, Cor.4.2 / Thm4.1](https://web.mat.upc.edu/simeon.michael.ball/puncturednullstellensatz.pdf#page=5) 的下界。此处的一行自足下界是：设 $T=yY$，取 $J(x)=\sum_{t\in S_2} F(x,t)/T'(t)$，其中分母表示在 $t$ 的一阶导数。拉格朗日内插令 $y$ 次数小于 $M$ 的项全部相消，故 $\deg J\le\deg F-M$；$J(0)\ne0$ 而每个非零 $s$ 至少 $k$ 重，故 $\deg J\ge kN$。不需要超平面覆盖猜想。超过阈值时只证明 (1) 上界。

**证明 (1)。** 设 $P(x)=xX(x), T(y)=yY(y)$。反复对 $P$ 作带余除法，得到唯一有限表示
\[
 X(x)^k=\sum_{i=0}^{k-1} P(x)^i A_i(x),\qquad \deg A_i\le N,
\]
因 $\deg P=N+1$ 且 $\deg X^k=kN<k(N+1)$。因 $T(0)=0,T'(0)=1$，存在唯一形式逆 $b(u)\in uK[[u]]$ 使 $T(b(u))=u$。定义
\[
 L(y,u)=\frac{T(y)-T(b(u))}{y-b(u)}=\sum_{j\ge0}u^j B_j(y)\in K[[u]][y].
\]
这是多项式除差，而非在零点除零。$B_0=Y$；$L$ 关于 $y$ 的最高项系数是 $T$ 的首项常数，故 $j\ge1$ 时 $\deg B_j\le M-1$。取
\[
 F(x,y)=\sum_{i+j<k} P(x)^iT(y)^j A_i(x)B_j(y).
\]
在每个网格点的局部环完备化中，$P,T$ 均在极大理想中，因此 $F\equiv X^k L(y,T(y))\pmod{\mathfrak m^k}$。若 $y$ 是非零轴根，$y-b(T(y))$ 在此局部环可逆，分子相同而为0，故整个右式为0。若 $y=0$ 且 $x$ 是非零轴根，则 $X^k$ 已消失 $k$ 重。在原点 $F(0,0)=X(0)^kY(0)=1$。取 $j=0$ 的总和恰为 $X^kY$，次数 $kN+M$。$j\ge1$ 时由 $n\ge m$ 有 $in+jm\le(k-2)n+m$（$k=1$ 时此部分为空），故次数至多
\[
 (k-2)n+m+N+M-1=kN+M+k-2-(N-M).
\]
证毕。如需次数“恰等于”上界而非不超过，乘白点处不消失的一次式的适当幂即可。该构造以网格消失理想的坐标 $P,T$ 表示，主动选择白点的形式逆分支；不是将次数全乘以 $k$ 的普通指标幂。

## 定理二：重复竖因子究竟何时可能

在 C2 的阈值假设 $m\le n-k+2$, $k\le n$ 下，存在次数恰为 $kN+M$ 的 $k$ 重保护多项式，具有所有非零竖线至少 $k-2$ 次、所有非零横线至少1次，**当且仅当**
\[
                      (k-1)M\le 2N.                                 \tag{2}
\]
$k=1$ 时竖线条件作空条件，取 $XY$；$k=2$ 时取 $F=YX(X+Y-1)$。下讨论 $k\ge3$。因此 C1 对每个 $2\le m<n$ 的任意给定轴集合都成立。但 C2 整体**不成立**：取 $(n,m,k)=(8,6,4)$，乃至 $S_1=\{0,\ldots,7\}$、$S_2=\{0,\ldots,5\}$。若次数33且含七条竖线各二次，则 $F/X^2$ 次数至多19；在 $x=0$ 其一元限制非零，却必须有五个不同四重根，故至少20次。该反例与横线因子条件无关。

**必要性。** 令 $h=k-1$。剥去 $X^{k-2}$ 后限制 $x=0$；它非零，且每个 $t\ne0$ 均需 $k$ 重。因此 $kN+M-(k-2)N\ge kM$，即 (2)。

**充分性。** 置 $u_i=[x^i]X$（超次数设0），$S=\sum_{i=0}^{h-1}u_i x^i$，$c_i=[x^i]XS$，$\gamma=(h-1)Y'(0)$。选多项式 $B=\sum_{i=0}^N x^i B_i(y)$ 如下：
\[
\begin{array}{ll}
B_0=Y^{h-1}-1,\qquad\qquad&\text{（这是 }c_0=1\text{ 的特殊情形）},\\
B_i=c_i(Y^r-1)+(\gamma u_i-c_i rY'(0))yY^r,
   &1\le i<h-1,\quad r=h-1-i,\\
B_i=\gamma u_i y,& h-1\le i\le N .
\end{array}
\]
于是 $B(x,0)=0$，$B_y(x,0)=\gamma X(x)$。且在每个非零 $t$ 附近，$B+XS$ 在 $(0,t)$ 至少 $h-1$ 重：对 $i<h-1$，其 $x^i$ 系数被 $Y^{h-1-i}$ 整除，剩下各项已被 $x^{h-1}$ 整除。令
\[
 G=X\,[X+(Y-1)S]+YB=X(X-S)+Y(XS+B),\quad F=X^{k-2}YG .
\]
在 $s,t\ne0$ 的内部点 $G$ 至少一重；在 $(0,t)$，$X-S$ 可被 $x^h$ 除而 $Y(XS+B)$ 至少 $h$ 重；在 $(s,0)$，由 $G(x,0)=X^2$、$G_y(x,0)=X(Y'(0)S+\gamma)$ 得 $G$ 至少二重。于是 $F$ 完全达标，且白点为1。

次数核算：$X[X+(Y-1)S]$ 的次数至多 $\max(2N,N+M+h-1)$；后者第二项因原阈值 $M\le N-h+1$ 不超过 $2N$。$YB_0$ 的次数不超过 $hM\le2N$。中间系数贡献次数 $\le i+M+rM+1=hM+1-i(M-1)$；$M\ge2$ 时至多 $hM$，$M=1$ 时至多 $h+1\le 2N$（$h\le N, N\ge2$）。当 $i\ge h-1$，总次数不超过 $N+M+1\le N+M+h-1$。故 $\deg G\le2N$，乘回底因子后次数 $\le kN+M$。且 $F(x,0)=X(x)^k$；走到精确声明的次数也可乘白点不灭的一次式。证毕。

## 来源、重放、边界

- [thesis record，2024-06-21](https://repository.tudelft.nl/record/uuid:6bd5107d-dead-4c26-9393-5b8952fe98a9)。这三个编号来自学位论文而非 DDLY 的同编号问题或期刊同行评审结果。[Bishnoi–Boyadzhiyska–Das–den Bakker 2023](https://arxiv.org/abs/2305.00825) 研究**直线**覆盖；本稿的 $F$ 不被要求全分解。
- 解题证据为上述显式符号恒等式，而非程序的有限维数测试。独立原坐标 $\mathbf F_{1009}$ 验算：`python astra_max_plane/verify_verlinde_rectangle.py`。界 (1) 不假装刻画阈值外的全部最小次数。
