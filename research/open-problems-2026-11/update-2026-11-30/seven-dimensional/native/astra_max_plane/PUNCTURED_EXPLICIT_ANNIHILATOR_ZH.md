# 固定维布尔穿孔问题的构造性全维严格上界

此前的 [Noether 证明](08-polynomial-grid-01.md#item-311998ef2c06)给出了 $\lambda_n=\lim_k p_n(k)/k<2$，却没有一般维数下何时至少节省一次的显式界。以下给出可直接生成系数的（很粗的）封闭公式。若 $n\ge2$，令
$$
 \omega=\lfloor n/2\rfloor,\quad M=2^n-n-1,\qquad
 K=1+\omega\,\frac{n^M-1}{n-1}.
$$
则 $p_n(K)\le2K-1$，于是 $\lambda_n\le2-1/K$。实际上每个 $k\ge K$ 均有 $p_n(k)\le2k-1$。在 $n=2$ 给 $K=2$（锐），$n=3$ 给41（并不锐；真实门槛为5）。不把双指数常数说成接近实际的阈值。

## 一个共同、首项不含参数分母的微分算子

令 $R=\mathbb Q[y_1,\ldots,y_n]$，$z$ 记录总次数，$P(z)=\prod_i(1-4y_i z)$，
$f_S(z)=\prod_{i\in S}(1-4y_i z)^{-1/2}$。更一般地要省 $c\ge1$ 次时，在白点的所有形式正规块中，需要共同消掉的顶层以
$$
 \mathcal I=\{(S,l):l\ge0,\ 2l<|S|+c-2\}
$$
为指标。令 $\mathcal S$ 为出现过的不同 $S$，$M=|\mathcal S|$，$\omega=1+\max_{(S,l)\in\mathcal I}l$。若空则无任何顶层限制。要消去的系数列是 $[z^t]z^l f_S$。初始每个序列都为次数支集落在区间 $[a,b]=[0,\omega-1]$ 的多项式乘以 $f_S$。

记 $\theta=z\partial_z$。对每个 $S\in\mathcal S$ 顺序应用
$$
 \mathcal L_{S,a,b}=P(z)^{w}\, f_S\,\Big[\prod_{j=a}^b(\theta-j)\Big] f_S^{-1},
             \qquad w=b-a+1.
$$
这是 $R[z]$ 上的微分算子。确实 $\theta\log f_S=N_S/P$，$N_S\in R[z]$ 次数至多 $n$，常数0。若对 $p(z)f_T$ 施用 $w$ 个共轭算子因子，每一步的有理作用为 $\theta+(N_T-N_S)/P-j$；若先前分母为 $P^h$，新分母为 $P^{h+1}$，分子次数至多增 $n$（求 $\theta(P^{-h})$ 亦满足）。最左的 $P^w$ 准确清分母；将普通函数代入对应 $T=\varnothing$，或逐项对 $\theta$ 正规序，也即算子系数在 $R[z]$ 而非 $\mathrm{Frac}(R)$。它的 $z^0$ 系数为 $\prod_{j=a}^b(\theta-j)$。

若 $T=S$，任何支在 $[a,b]$ 的乘子均被杀尽。对其余 $T$，新的多项式乘子上限 $b+nw$；下限是 $b+1$，因为 $p f_T/f_S$ 在 $z=0$ 处起始次数不小于 $a$，而中间的 Euler 多项式消去 $a,\ldots,b$ 全部系数。再乘 $P^wf_S/f_T$ 是单位，不会降阶。所以下一轮区间恰可取
$$ [a',b']=[b+1,b+nw],\qquad w'=nw .$$
已被杀尽的目标也永不再现。$M$ 轮合成 $\mathcal L$ 杀掉所有 $z^l f_S$，其正规序表示为
$$
 \mathcal L=\sum_{j\ge0} z^j A_j(y;\theta),\qquad
 A_0(y;t)=(t)_{\underline{N}},\qquad
 N=\omega(1+n+\cdots+n^{M-1}).
$$
全是有限和。各 $A_j$ 的每项在 $y$ 中齐次 $j$，因为原式所有参数只通过 $zy_i$ 出现；$A_0$ 的 falling factorial 来自各轮相邻且不重复的区间分割 $0,\ldots,N-1$。

## 从算子明确恢复白值为1的共同乘子

令 $L=k-1\ge N$，在每个指标 $(S,l)$ 分别取被杀序列的 $z^L$ 系数。设 $V_t^S(l)=[z^t]z^l f_S$，得
$$
 0=A_0(L)V_L^S(l)+\sum_{j=1}^L A_j(y;L-j)V_{L-j}^S(l).
$$
设 $W_0=1$, $W_j(y)=A_j(y;L-j)/(L)_{\underline N}$，则 $W_j$ 是普通的 $j$ 次齐次多项式，同一份 $W=\sum W_j$ 对全部 $(S,l)$ 同时消掉顶部。由[白点形式分支构造](08-polynomial-grid-01.md#item-311998ef2c06)，取 $u_T$ 块系数为 $W(y)\prod_{i\in T}(1-4y_i)^{-1/2}\pmod{(y)^k}$；其他符号点全部至少 $k$ 重，白点值 $2^n$，普通次数至多 $2k-c$。这是构造而非因某些有理函数无极点就擅令系数为多项式。$c=1$ 时恰 $|S|\ge2$，$\omega=\lfloor n/2\rfloor$，得首页公式；$n=1$ 直接用一次因子幂。
