# Question 13 的有限有效版：给定允许缺口 R，一次扫描用的截顶尺度至多是 R 的十四次多项式

本页为[完整实系数充要定理](QUESTION13_COMPLETE_ZH.md)给出**显式**常数，特别是必要方向无需对子列取极限。常数取很粗方便复算，并非声称指数或数值最优。保留该文记号：增广数组总和2，$E$ 的标签或者非整数、或者整数 $\ge2$，$p$ 个单位，$q$ 个普通负整数 $-a_i$，$N=p+q$。若有非整数置 $s=N$；只含整数且 $E\ne\varnothing$ 时置 $B=\max E_{\rm value},s=\min(B-1,N)$。

## A. 从真实缺口给出统一系数证书

设 $R\ge1,n\ge4R+2,E\ne\varnothing,w\ge1-R/n$。令
\[
 e_*=2R+2,\quad C=(4R+4)^2,\quad J=10^4 C,\quad
 C_1=16C(e_*+1)J^2,\quad K_R=2\cdot10^4C_1^2,\quad \eta_R=(16C_1)^{-1}.
\]
则 $e=|E|\le e_*$，$p\ge n/R-1$，并且
\[
 \sum_i\min(a_i+1,L)\le(1-\eta_R)N,\qquad
 L=\max(1,\lfloor s/K_R\rfloor).
\]
所以 $K_R=O((R+1)^{14})$、$\eta_R^{-1}=O((R+1)^7)$，对零填充、分数分母、最大负步及其全体几何位置都统一。$e$ 界来自首标签预算，$p$ 界来自[尖锐单标签不等式](03-joint-capacities-01.md#item-ce4afe6723fd)：$E\ne\varnothing$ 使 $w<1$，此处 $w>1/2$。若 $L=1$，左边是 $q=N-p$，$p/N\ge1/(2R+2)>\eta_R$，已成立。以下设 $L\ge2$，所以活跃规模很大。

**有效普通队列引理。** 均匀排列 $m$ 个整数步 $1-b_i$, $b_i\ge0$，$T$ 为首达1，未达取无穷。若 $\mathbb E\min(T,m)\le C_0$，$C_0\ge1$，且 $h=\lfloor m/(10^4 C_0^2)\rfloor\ge1$，则
\[
                  \sum_i\min(b_i,h)<(1-1/(16C_0))m.                         \tag{1}
\]
否则封顶为 $h$，若总和仍高于 $m$ 再逐项削至 $m$。得到整数度 $b_i'\le b_i$，步均值 $0\le\mu\le1/(16C_0)$、方差 $v\le h$。较小度只会提前首达，令 $\tau=\min(T',\lfloor m/2\rfloor)$，则 $E\tau\le C_0$。有限人口中心部分和 $Z_j$ 的归一化 $Z_j/(m-j)$ 是鞅，见[主稿式(3)（可编辑排版源）](../manuscripts/complete_near_unit.tex)，故
\[
 EZ_\tau^2\le8vC_0,\qquad |EZ_\tau|\le4C_0\sqrt{v/m}.
\]
于是停止和 $ES'_\tau\le1/16+4/100$。但除至多 $3C_0/m$ 的半程边界事件外，停止和恰1；因 $\mu\ge0$，边界的负贡献至多 $\sqrt{24}C_0\sqrt{v/m}\le\sqrt{24}/100$，下界大于上界（$m\ge10^4 C_0^2$）。得证。

**含分数。** 省略一枚分数；总和是整数，所以至少还有一枚可见分数。原稿的先见异常夹逼给普通步的 $E\min(T,N)\le2(e-1)R\le C$，零可删且活跃维数不大于 $n$。对 $m=N,C_0=C_1$ 用 (1)，其截止 $h\ge L$，得结论。

**纯整数。** 省略一枚单位、删零，普通步数 $m=N-1$、普通负质量 $M=\sum a_i=p+D-2$，$D=\sum_{i\in E}d_i\le eB$；$\sum b_i=m+D-1$。令 $T$ 为普通首达1，$\sigma$ 首次不高于 $1-B$，$\tau=\min(T,\sigma,\lfloor m/2\rfloor)$。给定普通序，在 $\tau$ 完成前安排所指定的异常最大步 $B$ 先于所有其它异常，必直接越过1。故 $E\tau\le eR\le C$（主稿式(4)）。

若 $B/m>1/(eJ^2)$，在 $\tau$ 前暴露的负质量期望至多 $(2M/m)E\tau$，到达 $\sigma$ 需 $B-1$ 质量；对半程边界用 Markov。因 $M\le m+eB$、$B\ge2$ 得
\[
 E\min(T,m)\le C(1+2M/(B-1)+m/\lfloor m/2\rfloor)
             \le C(4+4m/B+4e)\le C_1.
\]
在 $m=N-1,C_0=C_1$ 用 (1)；$L\ge2$ 使其截止至少 $L$。

余下 $B/m\le1/(eJ^2)$。设 $\theta=J^{-2}$，此时 $D/m\le\theta$。$L\ge2$ 使 $B\ge4J$。反设 $l=\lfloor(B-1)/J\rfloor\ge B/(2J)$ 下已有 $\sum\min(b_i,l)>(1-\theta)N$。将普通度只封顶于 $2l$ 而不改变原先停时 $\tau$。新步均值 $|\mu|\le\theta$、方差 $v\le2l(1+\theta)\le4B/J$；由总度 $m+D-1$，超过 $2l$ 的标签比例至多 $2\theta/l\le4J\theta/B$。揭露的仍是完整标签，鞅估计保持有效。记坏事件为半程边界、已暴露超过 $2l$ 的度，或无此类暴露却达到了 $\sigma$。前两种概率分别至多 $3C/m,8CJ\theta/B$。最后一种有 $|Z_\tau|\ge B/3$ 或 $|\mu|\tau\ge B/3$，概率至多 $72vC/B^2+3\theta C/B$。合计
\[
 P(\mathrm{bad})\le302C/(JB).
\]
坏事件外新步停止和 $S'_\tau=1$。由 Cauchy，坏事件负贡献不超过 $\sqrt{8vC\cdot302C/(JB)}+\theta C\le100C/J+\theta C$。所以 $ES'_\tau>0.97$。但直接马氏期望给 $ES'_\tau\le4C\sqrt{v/m}+\theta C\le8C\sqrt{\theta/J}+\theta C<0.01$，矛盾。故在 $l$ 尺度已具 $\theta$ 余量；$L\le l,\eta_R\le\theta$。A 证毕。

## B. 从任一有限截顶证书直接上界真实缺口

反向也有不分子列的显式上界。若 $e\ge1$, $p\ge\alpha n>0$, $K\ge1$, $0<\eta\le1$，且上述截顶条件对 $L=\max(1,\lfloor s/K\rfloor)$ 成立，则
\[
 n(1-w)\le \frac{e+2K+8}{\alpha\eta}
 +\frac{16 e(e+1)}{\alpha\eta^2}
          \max\!\left\{\exp(4eK),(2/\eta)^{3eK}\right\}.                      \tag{2}
\]
这是温和与极大尺度都有效的保守证书。没有将“过了常数 $R$ 的必要检验”误说成“缺口自动 $\le R$”。

若 $s=N$（含分数，或整数 $B>N$），删除所有 $b_i\ge L$ 的负标号，个数 $k\le N/L\le2K$。保留区的正漂移至少 $\eta$，因为去掉费用 $kL$ 而只失去 $k$ 个标号。其首达期望不超过 $1/\eta$。省略任一异常值，其它异常及删掉的普通负步至多 $e-1+k$ 个。在保留区洗牌到第 $j$ 步以前见到某一指定外标的概率为 $j/(m'+1)$，$m'$ 为保留标号数；对所有外标作并集。$m'\ge p\ge\alpha n$，不发生抢先即首达支付1。于是 $n(1-w)\le(e+2K)/(\alpha\eta)$。若恰 $B=N+1$ 也属这一步。

设纯整数且 $2\le B\le N$；$N<8/\eta$ 时用 $n\le N/\alpha$ 结束。对 $L\ge2$ 直接选 $z=1-1/L$：$G_i(z)=1+\cdots+z^{a_i}\le\min(a_i+1,L)$，故几何端口和真实地线性收缩，不需要再抽取大负尾子列。$B\le2KL$，所以 $z^{-D}\le\exp(4eK)$。$L=1$ 时取 $z=\eta/2$，$q\le(1-\eta)N$，因此 $\sum G_i\le q/(1-z)\le(1-\eta/2)N$，而 $D<3eK$。任一情形，降下其他大正步的总体长 $m'=N+e-1$、单位数 $p'=p+e-1$、终端负赤字 $t=D-e-1$，满足 $\sum G_i/(m'-1)\le1-\eta/4$。几何级数 $\sum_{j\ge1} j(1-\eta/4)^{j-1}\le16/\eta^2$。由[终端森林界](02-near-unit-stability-01.md#item-c36465bd4836)与[互斥标记缺口恒等式](02-near-unit-stability-01.md#item-3795495d834c)，以及 $(m'+t)/m'\le1+e, n/p'\le1/\alpha$，即得 (2)。
