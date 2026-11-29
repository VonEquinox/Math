# 一个可直接由系数计算的生日碰撞指标

这是[近单位权的非整数分支](02-near-unit-stability-01.md#item-f11a264b7e5b)的定量加强。对普通 $N\ge1$ 个整数步 $x_i\le1$ 写 $d_i=1-x_i\in\mathbb Z_{\ge0}$。依随机排列读取，直到首达1，或耗完 $N$ 步；记所读步数 $Z$。若 $\sum d_i\le N$，置 $e_i=d_i$。否则取最小整数 $L$ 使 $\sum\min(d_i,L)\ge N$，先置 $e_i=\min(d_i,L-1)$，再从 $d_i\ge L$ 的标签选恰好所需个数各加1，至 $\sum e_i=N$（并列任意，不改 $e$ 的多重集）。定义
\[
 H=N-\sum_i e_i,\qquad S=\sum_i e_i(e_i-1),\qquad
 \rho=\frac{N}{1+H+\sqrt S}.
\]
先排序再寻阈值仅 $O(N\log N)$ 算术操作。结论为
\[
           \rho/8\le \mathbb EZ\le 36\max(1,\rho^2).                    \tag{1}
\]
若 $\sum d_i\le N$，两侧其实均为同阶 $\mathbb EZ\asymp \rho$，绝对常数（下文给自含证明）。一般情况下右侧的平方**确实需要**。因此即使容许递增多个、任意大负步，只要原真实系数里至少一个非整数，$w_n=1-O(1/n)$ 的充要条件，就是异常（非整数或至少2的整数）标签数有界，且余下普通系数满足 $H+\sqrt S=\Omega(N)$。条件不涉及随机量、平面权或未知删项个数。

### 1. 任意截形的精确下界

对任意 $0\le e_i\le d_i$、$D=\sum e_i\le N$，记 $E_j(e)$ 为 $j$ 次基本对称多项式，$a_j=E_j(e)/\binom Nj$。用[匹配和根路径比较](02-near-unit-stability-01.md#item-f11a264b7e5b)，
\[
      \mathbb EZ\ge R(e):=\sum_{j=0}^{N-1}(1-j/N)a_j .                 \tag{2}
\]
具体地，有 $N$ 个槽，$H=N-D$ 个空槽，另有 $e_i$ 个属主人 $i$。均匀取 $j$ 个不同槽，既不取空槽也不取相同主人两次，其概率恰是 $a_j$。并集界遂给
\[
  1-a_j\le jH/N+\tbinom j2 S/[N(N-1)].
\]
当 $j\le\rho/4$ 且 $N\ge2$ 时，此损失至多 $1/4+1/16$，而 $1-j/N\ge3/4$；把 (2) 的这些项相加，得 $\mathbb EZ\ge\rho/8$。当 $\rho<8$ 可直接用 $Z\ge1$，也包括 $N=1$。

这里的均衡截形同时在所有截形中最大化 $R(e)$：先将出度尽可能补至 $\min(N,\sum d_i)$；任意可行的单位「从大加到小」操作 $a,b\mapsto a-1,b+1$（$a\ge b+2$，$b<d_i$）不减每个 $E_j$，因为两者之和不变而积增大。反复至无此操作即是所述阈值形式（若已无容量则各坐标从不变）。这点并非 (1) 成立的前提。

### 2. 直接上界与平方幂的尖锐性

若 $H\ge\max(1,\sqrt S)$，必未截顶，普通原总漂移为 $H$；[停止前漂移不低于平均](02-near-unit-stability-01.md#item-f11a264b7e5b)给 $\mathbb EZ\le N/H\le3\rho$，其推导不用负步下界。$H=S=0$ 时用 $Z\le N$。其余 $S\ge1$ 且 $\sqrt S\ge H$，因此 $N^2/S\le9\rho^2$。

一般的删除上界：若从原 $N$ 标签删去 $r$ 个后，剩余普通步总漂移 $s>0$，则 $\mathbb EZ\le(r+1)N/s$。确实删后首达 $T'$ 必有限且 $\mathbb ET'\le (N-r)/s$；先行均匀插回 $r$ 个标记，若它们均不在删后命中前，则 $Z=T'$，否则用 $Z\le N$。给定 $T'$，干扰概率至多 $r T'/N$。这对任意删除值都成立。

未截顶时令 $M=\max d_i$，则 $M-1\ge S/D\ge S/N$。删一个最大项，余漂移为 $H+M-1>0$，故 $\mathbb EZ\le2N^2/S$。截顶且 $L\le2$ 时 $S\le N$，直接用 $Z\le N\le N^2/S$。截顶 $L\ge3$ 时，删全部 $r\ge1$ 个 $d_i\ge L$ 标签；其截形均至少 $L-1$，未删者未经改变。因此余总漂移为 $\sum_{d_i\ge L}(e_i-1)\ge r(L-2)$。且 $S\le N(L-1)$，遂 $\mathbb EZ\le2N/(L-2)\le4N^2/S$，证完 (1)。

例：$N=q^2$，$q$ 个原出度恰为 $N$，其余为0。若首步是出度0便立刻停，否则至少有 $N$ 个待处理单位，故 $Z=N$。所以 $\mathbb EZ=1+q(1-1/N)$；均衡截形恰 $q$ 个出度 $q$，$H=0,S=q^2(q-1)$，从而 $\rho\asymp\sqrt q$。不能将 (1) 的右边换成任何次方 $2-\varepsilon$。加一个非整数异常时，原平面权还满足 $n(1-w)=\mathbb E[\min(T,n)]$，与 $\mathbb EZ$ 差至多1；故该差距也出现在实际超平面上。

### 3. 未截顶时，指标与期望在绝对常数内相等

首先，对 $D\le N$ 的**真实**出度（即 $d=e$）有 $R(e)\le\mathbb EZ\le2R(e)$。下界是 (2)。上界沿用同一随机匹配耦合：将探出的槽标签次序补全成全部 $N$ 标签的均匀次序，设其中根标签的位置为 $U$。$U$ 是均匀的 $1,\dots,N$，独立于根及删去根后的标签次序，故独立于由后二者确定的理想队列长度 $Z$。如未读到重复的根，图搜索完全跟上理想队列；若第 $U$ 次槽暴露才露出根，此时至少已发现 $U$ 个顶点。因此可达点数至少 $\min(Z,U)$，条件期望 $Z-Z(Z-1)/(2N)\ge Z/2$。由路径精确公式可达点数的均值正是 $R(e)$。

最后证明任意截形 $R(e)=O(\rho)$。设 $A=H+\sqrt S$，$A\le H+D=N$。若 $A\le8$，平凡 $R(e)\le N\le9\rho$。否则取 $k=\lceil4N/A\rceil$，$4\le k\le N$。给均匀 $k$ 槽无放回样本，$X$ 数命中的空槽以及命中的同主人无序槽对。则 $a_k=\Pr(X=0)$，且
\[
 \lambda:=\mathbb EX=kH/N+(k)_2S/[2(N)_2]\ge1.
\]
若 $H\ge A/2$ 第一项至少2；否则由 $k\ge4$ 第二项至少 $3/2$。两个互不交的标记被随机定长子集同时选中的概率不超过各自概率的积。带公共槽的两种不同标记，只可能来自共享槽的同主槽对；有序这样的两对共 $\sum_i(e_i)_3\le S^{3/2}$。因此
\[
 \mathbb EX^2\le\lambda^2+\lambda+(k/N)^3S^{3/2}\le\lambda^2+\lambda+125.
\]
由 Cauchy–Schwarz，$1-a_k\ge\lambda^2/\mathbb EX^2\ge1/127$。

还须排除长尾。已安全取到某非空主人标签 $s$ 后，剩余样本上同事件等于将该标签和度 $e_s\ge1$ 删除、总槽数降1（它未取的该主槽全变为空槽）。对非负整数 $e$ 且 $D\le N$，这种删除**不会增大**任何安全未碰撞概率 $a_j$。确实，若 $F_j=E_j(e_{-s})$，则在每个乘积非零的 $(j-1)$ 元集以外，余总度至多 $D-e_s-(j-1)\le N-j$；故 $j F_j\le (N-j)e_s F_{j-1}$，正好等价于 $F_j/\binom{N-1}j\le(F_j+e_s F_{j-1})/\binom Nj$。删后仍有 $D-e_s\le N-1$，可迭代。所以 $a_{j+k}\le a_j a_k$；每 $k$ 次暴露的生存率按几何级数衰减。结论 $R\le\sum_{j<N}a_j\le127k\le715\rho$，结合前一段给出 $\mathbb EZ\asymp\rho$。绝对常数未优化。

[可执行的压缩证书](../programs/02-near-unit-stability-01.md#item-0581c0c1f79d)接受有理系数与重数，不枚举 $2^n$ 顶点且无须展开重数，输出 $n(1-w)$ 的严格有理区间。对于 $\sqrt S$ 主导的小缺口，代码直接对 (2) 中并集界为非负的前缀作有限三次多项式求和，不使用浮点平方根。另见[极大非整数近权法向的高度与轨道数](02-near-unit-stability-01.md#item-55996901f1e6)。[精确小型生日核验](../programs/02-near-unit-stability-01.md#item-547874d8a567)及其[重放输出](../evidence/verification_logs-02.jsonl#L180)。
