# 论文长方形上界何时真的最坏？方形接触阶与非方形整段精确式

沿用[白点正规形 (1)–(3)](08-polynomial-grid-01.md#item-225a622b456b)。两轴非零值全是正实数，$N=n-1,M=m-1,n\ge m\ge2$，$\Delta=n-m$。$D_0=kN+M$，$h=k-1$。若 $k>\Delta+2$，Verlinde 的上界是 $D_{\rm top}=D_0+k-2-\Delta$。下文研究**何时这个上界恰好等于最优成本**，不把“至少再省一次”说成其它重数的完整解。

## 1. 方形：每一对轴至多有一个高重数最坏情形

设 $n=m$，记 $\alpha=X'(0)/Y'(0)>0$。比较两个归一后的一元根多项式 $X(x),Y(\alpha x)$。它们的常数和一次项已经重合；令 $r\ge2$ 为发生第一个差异的次数，完全相同设 $r=\infty$。

**定理 A。** 实正方格 $k=3$ 总有 $p_3=D_{\rm top}$；对每个 $k\ge4$，
\[
               p_k=D_{\rm top}\quad\Longleftrightarrow\quad r=k-2.        \tag{A}
\]
因此每一固定方格至多另有一个最坏重数。反之对每个 $4\le k\le n+1$，存在 $n\times n$ 的方格取得这个粗上界：从任意正的互异非零坐标出发，取 $X$ 后把其 $x^{k-2}$ 项作充分小非零扰动，使所有 $N$ 个正实简单根仍保持正且互异；一次和常数不变，故 $\alpha=1$，正好首差 $r=k-2$。$k>n+1$ 不可能达到最坏。这是一般可重现构造，不限整数坐标。

**证明。** 试上界少一次，即 $e=D-D_0=h-2$。低于顶层 $i+j=h$ 的进位块均自动可行，因为 $2-n\le0$。顶层只需 $[W]_h=[Wb]_h=[Wc]_h=0$，$[\cdot]_j$ 是两个局部变量 $(s,t)$ 的 $j$ 次齐次项，$b,c$ 分别是 $xX,yY$ 的形式逆。令 $q=h-1=k-2$，$g_x(s)=b(s)/s$，$g_y(t)=c(t)/t$。先设 $W_h=0$。第二、三条件等价于 $[Wg_x]_q=[Wg_y]_q=0$。因二者常数都1，选择 $W_q$ 可解其中之一；剩下
\[
 [WG]_q=0,\qquad G=g_x(s)-g_y(t),\quad G_1=L=A s-C t,
\]
其中 $A=-X'(0)>0,C=-Y'(0)>0$。在切线 $L=0$ 即 $t=\alpha s$ 上，$G$ 的首个非零项阶数正为 $r$：$c(\alpha s)/\alpha$ 是 $yY(\alpha y)$ 的形式逆，两个以恒等线性项开头的级数在首次有别的次数上，逆级数也首次有别；再除以 $s$ 即所述对应。

若 $q=r$，限制在切线上，$W(0,0)G_r|_L\ne0$，不可能。若 $q<r$，则 $G_q$ 被 $L$ 除，可取 $W(0,0)=1$、$W_{q-1}=-G_q/L$，其余较低项为零。若 $q>r$，令 $W_{q-r}$ 为适当的 $s^{q-r}$ 倍数，先在切线上消掉 $G_q+W_{q-r}G_r$，再取 $W_{q-1}$ 消掉所得 $L$ 的倍数。$1\le q-r\le q-2$ 保证两个选择互不干涉。随后选 $W_q$ 即如所需。$r=\infty$ 归入 $q<r$。得证。$k=3$ 为[已证 Question 3](08-polynomial-grid-01.md#item-225a622b456b)。$k=4$ 给原先的 $\rho$ 判据。

## 2. 非方形：超阈后只在第一个乘数上最坏

**定理 B。** 若 $\Delta\ge1$，且 $k>\Delta+2$，则 $p_k=D_{\rm top}$ 当且仅当 $k=\Delta+3$。另外若
\[
              k\le \min(n+1,\ 3\Delta+3),
\]
则有完整整数值
\[
             p_k = D_0+\max\!left(0,\left\lceil\frac{k-2-\Delta}{2}\right\rceil\right).    \tag{B}
\]

**最坏分类的证明。** 对 $k=\Delta+3$ 由[肯定与否定两侧](08-polynomial-grid-01.md#item-225a622b456b)得恰 $D_0+1$。对更大的 $k$ 令 $e=h-2-\Delta\ge1$，试 $D_0+e=D_{\rm top}-1$。仅取单变量白响应 $W(s)$，规定
\[
 W(P(x))\equiv X(x)^k R(x)/P'(x)\pmod{x^k},\quad R(0)=1,\quad \deg R\le e.        \tag{4}
\]
则 $[s^{h-j}]W(s)b(s)^d=[x^{h-j-d}]X(x)^jR(x)$，由留数换元直接得到。所有非顶层块已自动满足次数，因为 $h-e=2+\Delta\le n$。纯 $x$ 顶块 $(h,0)$ 需要 $R$ 次数 $\le e$，正好成立。混合 $(h-1,1)$ 的唯一可能非自动要求是 $[x^{h-1}]XR=0$；$j\ge2$ 时 $h-e-j\Delta\le1$，至多只要求 $[s^{h-j}t^j]W=0$，对单变量 $W$ 自动。若 $h-1>N$ 取 $R=1$；否则取 $R=1-([x^{h-1}]X/[x^{h-2}]X)x$，正坐标使分母非零。由正规形即实现节省。

**完整扇形的证明。** 当 $k>\Delta+2$，令 $a=k-2-\Delta>0,e=\lceil a/2\rceil,C=\lfloor a/2\rfloor$。若 $k\le3\Delta+3$ 则 $C\le\Delta$，所以 $h-e-2\Delta\le1$，$j\ge2$ 仍自动。若亦 $k\le n+1$，低于 $h$ 的进位不再需要任何约束。顶层剩下的条件全部由 (4) 和
\[
            [x^v]XR=0\qquad(e+\Delta+1\le v\le h-1)               \tag{5}
\]
保证。这是连续 $C$ 个系数，而 $C\le e$。为自足起见，设 $v_0=e+\Delta+1$。若 $v_0>N$，取 $R=1$。否则令 $\deg R\le C,R(0)=1$，解线性系数方程 (5)；矩阵是 $([x^{v_0+i-j}]X)_{0\le i<C,\ 1\le j\le C}$。去掉行列中的交替号，写 $z_s=1/s>0$，元素为 $e_{v_0+i-j}(z)$。其行列式是矩形 Schur 多项式 $s_{(C^{v_0-1})}(z)$：这是对偶 Jacobi–Trudi 恒等式（转置不改行列式），约定 $e_0=1$、范围外取0。矩形高度 $v_0-1\le N$，有半标准填表且每一项都正，故非零。$C=0$ 取 $R=1$。这就给出上界；[Descartes 系数缺口](08-polynomial-grid-01.md#item-225a622b456b)给出完全相同的下界。

## 3. 外部数学背景及独立检验

原始题来自[Lander Verlinde 2024，第49–52页](https://repository.tudelft.nl/file/File_84835409-4d57-41ea-853e-318cdce06d8b#page=59)。定理 A,B 给该论文粗上界的等号分类，非算法外推。小有理数表用 [全原坐标、非对称 Hasse 矩阵程序](../programs/10-general-tools-03.md#item-941305bdf74c) 独立重放；$k=4$, $\{1,2\}\times\{1,2\}$ 非零轴与 $\{1,2\}\times\{1,3\}$ 例的成本分别11、12。
