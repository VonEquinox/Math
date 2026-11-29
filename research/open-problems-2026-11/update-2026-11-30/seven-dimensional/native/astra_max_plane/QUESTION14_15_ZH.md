# 两个正式开放问题的统一答案：超立方体最优超平面覆盖的最终整数缺口

**问题与答案。** 对固定维数 $n$，设 $f(n,k)$ 为避开原点、把每个其他布尔顶点至少覆盖 $k$ 次的实仿射超平面的最小数目。允许重复。令 $H_n=1+1/2+\cdots+1/n$。Das、Djaljapayan、Lin、Yu 在[期刊原文，第15页，Questions 14–15](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i4p37/pdf)记的是**上取整**（初版[§5.3–5.4](https://arxiv.org/html/2306.07574)也一样）。下面证明，对每个固定 $n$ 及所有充分大 $k$，
\[
 \boxed{\quad\lceil kH_n\rceil\le f(n,k)\le \lceil kH_n\rceil+1.\quad}                 \tag{A}
\]
因此 Q14 答**否**；Q15 答**是**，可取 $C=2$。文献 Theorem 10 已给某些固定 $n$ 无穷多 $k$ 真的要多一张，故通用“加一”不能去掉。这里不对小 $k$ 作此上界的主张。下面给出更强的、只需一维数值半群的精确最终公式和一类具有稀疏描述的最优解。

## 1. 一个自然的整数格与特殊列

令 $I=2^{[n]}\setminus\{\varnothing\}$，$q_s=s\binom ns=n\binom{n-1}{s-1}$，$w_S=1/q_{|S|}$，$L=\mathrm{lcm}(1,\ldots,n)$。一个平面的迹是 $a_h=(1_{S\in h})_{S\in I}$。其权 $w\cdot a_h\le1$，见原文 Theorem 3。故 $f\ge\lceil kH_n\rceil$。

称以下列为**一星列**：取非空活跃支持 $A\subseteq[n]$，中心 $i\in A$，以及整数 $0\le t\le |A|-1$；法向量在 $A\setminus\{i\}$ 上为1，在 $i$ 上为 $1-t$，其余为0；右端为1。每个均权1。确实，先取 $A=[n]$：不含 $i$ 的命中为其余 $n-1$ 个单点，含 $i$ 的命中恰是第 $t+1$ 层中含 $i$ 的所有集合，其合权 $1/n$。增加零坐标不改权，因为 $w_{n,s}+w_{n,s+1}=w_{n-1,s}$。特别任意非空 $A$ 的二元法向 $1_A$ 均在族内。设一星列矩阵为 $C$，列格为 $\Lambda$。

**格定理。** $\displaystyle\Lambda=\{y\in\mathbb Z^I:w\cdot y\in\mathbb Z\}$，商群是循环群 $\mathbb Z/L\mathbb Z$。特别，一星列已生成全部权1列的整格。

先取整数幺模基 $X_T(S)=1_{T\subseteq S}$，$T\in I$；按包含序矩阵单位三角。二元法向对应列
\[
 B_A(S)=1_{|A\cap S|=1}=\sum_{\varnothing\ne T\subseteq A}(-1)^{|T|-1}|T|X_T(S).
\]
这是 $1_{j=1}=\sum_{t=1}^j(-1)^{t-1}t\binom jt$。对 $A$ 做整 Möbius 反演，知 $|T|X_T\in\Lambda$，商群 $G$ 有限且指数整除 $L$。又 $w\cdot X_T=1/|T|$，因为
\[
 \sum_{s=t}^n\frac{\binom{n-t}{s-t}}{s\binom ns}
  =\frac{1}{t\binom nt}\sum_{s=t}^n\binom{s-1}{t-1}=\frac1t .
\]
故 $w\bmod1$ 在 $\mathbb Z^I$ 上的像恰为阶 $L$ 的循环群；$\Lambda$ 在其核内。

**唯一非平凡一步：任一素数下亏秩至多1。** 对每个素数 $p$ 做维数归纳，证明模 $p$ 左核至多一维，且每个核向量按层恒定。$n=1$ 左核为0。设 $z$ 消灭 $C$ 各列。全1列给 $\sum_i z_{\{i\}}=0$。将全活跃一星列与之相减，得到每个 $i$、每层 $1\le s\le n$ 的关系
\[
  \sum_{S\ni i,\ |S|=s}z_S=z_{\{i\}}.                                    \tag{1}
\]
令 $s=n$，所有单点相等。对某个坐标 $j$ 只取零第 $j$ 系数的低维一星列，得缩维向量 $(z_T+z_{T\cup\{j\}})_{\varnothing\ne T\subseteq[n]\setminus\{j\}}$ 落于上一步核；注意空集及第 $j$ 单点都不命中。若上一步核是0，全部缩维为0，于是 $z_S=(-1)^{|S|-1}z_{\{1\}}$，已经完成判界。否则取各坐标系统中统一按层的非零生成元 $u_t$，则
\[
                 z_T+z_{Tj}=\lambda_j u_{|T|}.                             \tag{2}
\]
若 $u_1\ne0$，由单点相等并交换 $i,j$ 知各 $\lambda_j$ 相等。若 $u_1=0$，$u$ 非零故某 $1\le t\le n-2$ 有 $u_t+u_{t+1}\ne0$。对 $i,j$ 外任选 $t$ 元 $T$，从两种次序算 $z_{Tij}$，得到 $(\lambda_i-\lambda_j)(u_t+u_{t+1})=0$，故仍相等。式(2)和单点相等归纳给所有 $z_S$ 按层恒定，写 $z_s$。

若 $n$ 是 $p$ 幂，式(1)给 $\binom{n-1}{s-1}z_s=z_1$，系数模 $p$ 等于 $(-1)^{s-1}$，所有项由 $z_1$ 决定。若 $n$ 不是 $p$ 幂，取一次缩维的核只可能是 $z_s=(-1)^{s-1}a$；若 $a\ne0$，式(1)将迫使所有 $\binom{n-1}{s-1}=(-1)^{s-1}\bmod p$，故 $(1+x)^n$ 中所有中间项模 $p$ 为0。这只可能在 $n$ 为 $p$ 幂：写 $n=p^rm$、$p\nmid m$、$m>1$，则 $x^{p^r}$ 的系数为 $m\not\equiv0$。所以缩维映射在该情形单射，而目标维数至多1。归纳完成。

由有限阿贝尔群分解，$\dim_{\mathbb F_p}\ker C^\top\le1$ 说明 $G$ 的每个 $p$ 部分至多一个循环因子，故 $G$ 本身循环。其指数整除 $L$，又满射到阶 $L$ 的像；因此两个群相同，格定理证毕。

## 2. 从有符号整组合到实际覆盖：一定先证全列正的均匀覆盖

二元方阵 $B_{S,A}=1_{|S\cap A|=1}$ 对称，上一节的幺模分解证明其在有理数上可逆；$B^\top w=\mathbf1$ 且 $w>0$，故 $Bw=\mathbf1$。要让**全部**一星列获得严格正系数，先对非二元列统一给充分小的有理数 $\epsilon>0$，再由 $B^{-1}$ 从上述 $w$ 校正二元列；有限维连续性保证仍严格正。清分母得 $Cx^0=P\mathbf1$，其中 $P$ 为正整数，$x^0$ 在全部列**逐项正整数**。

因此对任一固定非负整数超额向量 $e$ 和指定模 $P$ 的 $k_0$，若 $w\cdot(k_0\mathbf1+e)\in\mathbb Z$，格定理给一个（可能有负项的）整数向量 $x$ 满足 $Cx=k_0\mathbf1+e$。对充分大整数 $j$，$x+jx^0\ge0$，其覆盖向量正是 $(k_0+jP)\mathbf1+e$。这是沿固定射线的饱和，不声称一星列半群处处正规。对于按有限余类选定的 $e$，取各类阈值的最大值得统一的 $k_*(n)$；可用 $\operatorname{lcm}(L,P)$ 作周期。

## 3. 半群及其缺口

定义 $G_n=\{\sum_{s=1}^n a_s/q_s:a_s\in\mathbb Z_{\ge0}\}$。上节 $w\cdot X_T=1/t$ 说明 $\operatorname{lcm}(q_s)=L$。若 $n=1,2$，显然一切非负 $L$ 格点均在 $G_n$。对 $n\ge3$ 只看 $t=1,\ldots,m=\lfloor(n+1)/2\rfloor$，因 $q_t=q_{n+1-t}$。令 $D_t=\mathrm{lcm}(q_1,\ldots,q_t)$，$v_t=D_t/D_{t-1}$。群 $(1/D_t)\mathbb Z/(1/D_{t-1})\mathbb Z$ 由 $1/q_t$ 生成且阶 $v_t$，故对每个 $1/L$ 格点逐级降阶，有 $a_t\in\{0,\ldots,v_t-1\}$ ($t\ge2$)，使原数减 $\tau=\sum_{t\ge2}a_t/q_t$ 成为 $1/n$ 的整数倍。由 $q_t/q_{t-1}=(n-t+1)/(t-1)$，有 $v_t\le n-t+1$。当 $m\ge3$，
\[
 \tau\le\sigma_n:=\sum_{t=2}^m\frac{v_t-1}{q_t}
 \le \frac{n-2}{n(n-1)}+
      \frac{(n-3)^2}{n(n-1)(n-2)}
 <\frac2n .                                                                \tag{3}
\]
此处 $t\ge3$ 有 $q_t\ge n\binom{n-1}{2}$，且 $m-2\le(n-3)/2$。$m<3$ 只需首项，同结论。故任一 $1/L$ 格点 $x\ge1/n$ 有 $x-\tau>-1/n$ 且为 $1/n$ 的整数倍，必非负，即 $x\in G_n$；一般地，$x>\sigma_n-1/n$ 即可。

对于任意超平面 $h$，缺损 $1-w\cdot a_h$ 是 $1/L$ 格点，按期刊 Theorem 3，或为0或至少 $1/n$。故**所有**（不限极大）平面的缺损均属于 $G_n$。对任一真实 $m'$ 张覆盖，把点超额 $e_S$ 与面缺损逐项相加，得到
\[
             m'-kH_n=\sum_{S\in I} w_S e_S +\sum_h (1-w\cdot a_h)\in G_n.\tag{4}
\]
反过来若 $m'-kH_n\in G_n$，可把此非负表示布置在每层任选一个顶点作超额；于是 $w\cdot(k\mathbf1+e)=m'\in\mathbb Z$。对固定剩余类，由§2只靠一星列便能最终实现，且每列权1保证列数恰是 $m'$。

**精确结论。** 令 $\delta_k=\lceil kH_n\rceil-kH_n$。对于任意固定 $n$，存在 $k_*(n)$，对全体 $k\ge k_*(n)$ 有
\[
 \boxed{f(n,k)=\lceil kH_n\rceil+
             \mathbf1_{\{\delta_k\notin G_n\}}.}                           \tag{5}
\]
确实，$\delta_k+1\in G_n$；$\delta_k$ 只依 $k\bmod L$，选择 $m'$ 时每个类只需一个固定超额表示。式(4)使 (5) 中的**下界对一切** $k$ 都成立，一星法得到上界的量词才是“固定 $n$，充分大 $k$”。不需要遍历非单位权极大超平面，不宣称所有最优解本来全是一星列，只断言存在同张数的纯一星最优解。取整数化币值 $a_s=L/q_s$，判定 $L\delta_k$ 的一维数值半群成员关系即可。当 $H_n$ 的最简分母为 $d$ 时，所有最终剩余类都达到调和下界当且仅当 $L/d$ 可由这些币值非负表示；否则 $\delta_k=1/d$ 的剩余类一定失一张。

**边界与对照。** $n=5$ 币为 $12,3,2$，唯一不可达的正币值为1，故恰一个最终余类多一张，印证 Clifton–Huang；$n=6$ 币为 $10,2,1$，每个最终余类均达到下界，但不排除其小 $k$ 例外。本文是独立推导的研究稿；无同行评审之意。

## 附录：一个可计算的充分大界与显式逆矩阵

可取 $k_*(n)=3^n[2q_{\max}+n^2 2^n(L-1)]$。此数只求统一有效，不宣称接近首次稳定的位置。因 $|T|X_T$ 属于二元列格 $B\mathbb Z^I$，有 $L\mathbb Z^I\subseteq B\mathbb Z^I$。对 $k\mathbf1+e\in\Lambda$ 的某个有符号整表示，将每个非二元一星列的系数模 $L$ 化到 $0,\ldots,L-1$，其差由二元格消化。非二元列数 $M\le n^2 2^n$。余下二元系数
\[
     x_B=kw+B^{-1}\Big(e-\sum_{j\notin B}x_j C_j\Big)
\]
已是整数，括号内各分量绝对值不超过 $2q_{\max}+M(L-1)$，因为所选总超额权 $<2$。

由 §1 的整数三角展开，二元方阵的逆矩阵有闭式
\[
 (B^{-1})_{T,S}=(-1)^{|T\cap S|-1}\frac1{u\binom nu},\qquad u=|S\cup T|.
\]
确切地说，$B=Z\operatorname{diag}((-1)^{|T|-1}|T|)Z^\top$，$Z_{S,T}=1_{T\subseteq S}$；以 $Z^{-1}$ 的布尔 Möbius 系数展开，剩余标量和等于 $\sum_{j=0}^{n-u}(-1)^j\binom{n-u}{j}/(u+j)=\int_0^1x^{u-1}(1-x)^{n-u}dx=1/[u\binom nu]$。因此第 $T$ 行绝对行和为 $2^{|T|}/|T|-w_T$：每个 $U\supseteq T$ 有 $2^{|T|}$ 种 $S$ 给 $S\cup T=U$，但需剔除空集一次。除以 $w_T$ 后比值小于 $2^{|T|}\binom n{|T|}\le3^n$。在所给阈值下 $x_B\ge0$，证明无任何非有效的搜索终止假设。经典 $L=\exp(O(n))$ 给此阈值亦为单指数。

[覆盖坏余类的全部维数分类与精确熵指数](04-cover-lattice-01.md#item-1e3082d6d378)。
