# 高阶负 Walsh 面：完整的奇素数不变量与精确最坏奇倍率

本篇不再只构造一个特殊分母，而是对[高偶阶负侧暴露面](WALSH_FACES_ZH.md)中**所有整覆盖向量**的奇数分母给出分类。讨论是固定张数、逐点精确的布尔超平面覆盖；一般允许非单位权列，并不等于均匀 $k$ 重覆盖新增未知值。

设 $N=n+1\ge q=2r\ge6$，固定 $Q\subseteq[N]$、$|Q|=q$。取所有切边齐次列 $(1,C_e)$ 和负侧的全部 $M=2^{q-2}$ 张中心切片 $(1,J_\eta)$，其中 $\eta$ 在 $Q$ 上的坐标乘积为 $s=(-1)^{r+1}$，以 $\eta\sim-\eta$ 取商。该侧无需剔除过原点的签名。用 $A$ 表示这些列，$L=A\mathbb Z^{\binom N2+M}$，$\bar L=\operatorname{span}_{\mathbb Q}(A)\cap\mathbb Z^{1+2^{N-1}-1}$；齐次首行计总张数，其余行计非零顶点的覆盖。它们[线性无关](ARBITRARY_SATURATION_ZH.md)，故在此闭面内，一个整向量的最小可实现倍率就是 $\bar L/L$ 中对应元素的阶（唯一实系数已经非负）。

定义正整数
\[
 K_{r,j}=\frac12\binom{2r}r\frac{\binom rj}{\binom{2r}{2j}}
        =\frac{\binom{2j}j\binom{2r-2j}{r-j}}{2\binom rj},
 \quad 1\le j\le\lfloor r/2\rfloor.
\]
它是平衡符号层上 $2j$ 阶字符和绝对值的一半；整体反号成对，故为整数。令
\[
 b_{r,j}=\binom{2r}{2j}\quad(2j<r),\qquad
 b_{r,j}=\tfrac12\binom{2r}r\quad(2j=r).
\]

**定理（每一奇素数 $p$ 的完整初等因子）。** 对任意奇素数，
\[
 (\bar L/L)_{(p)}\cong\bigoplus_{j=1}^{\lfloor r/2\rfloor}
        \bigl(\mathbb Z/p^{v_p(K_{r,j})}\mathbb Z\bigr)^{b_{r,j}}.
\]
若指数为零，该因子是平凡群。公式与额外标号 $N-q$ 无关。不加入“总张数整”的条件会错误地从平凡字符多算一个因子。

**证明。** 在 $\mathbb Z_{(p)}$ 局部化，让一切二幂可逆。实数定义的偶函数（整体变号不变）的点值表和全套偶 Walsh 系数由可逆线性变换联系；原点值恒0，可以无害补上。记 $x_\eta$ 为切片系数，$y_e$ 为边系数；$X_T=\sum_\eta\eta_T x_\eta$。$T$ 遍历 $Q$ 的偶子集，以 $T, Q\setminus T$ 配对，相补仅差符号 $s$；每取一代表即给出 $M$ 个正交字符，$x\leftrightarrow X$ 的变换在局部环内同样可逆。

在高阶 $T\subseteq Q, |T|=2j\ge4$ 上，只有切片贡献，覆盖的系数为 $\kappa_{2j}X_T$，其中 $2^{q-1}\kappa_{2j}=(-1)^j K_{r,j}$。对 $j>r/2$ 定义 $K_{r,j}=K_{r,r-j}$；对 $j=0,r$ 用相同公式定义 $K_{r,0}=\tfrac12\binom{2r}r$. 配对的绝对特征值一样，所以每个非平凡签名字符都恰产生条件 $K_{r,j}X_T\in\mathbb Z_{(p)}$：因 $q\ge6$，偶集与其补集至少一个阶数不低于4，故没有例外。平凡字符的满阶也提供 $K_{r,0}X_\varnothing\in\mathbb Z_{(p)}$。

在二阶 $T=e$ 上，$\widehat g(e)=-y_e/2+\kappa_2 X_e$，若 $e\not\subset Q$ 就没有后一项。若 $e\subset Q$，后一项已经由 $Q\setminus e$ 的高阶条件保证属于局部环，因此每个 $y_e\in\mathbb Z_{(p)}$。总张数是 $m=\sum_e y_e+X_\varnothing$，所以进一步强制 $X_\varnothing\in\mathbb Z_{(p)}$，强于满阶原来的条件。反过来，这些约束也足够：零阶中的切片项为 $\kappa_0X_\varnothing$，切面项为 $\sum y_e/2$，都在局部环；所有其它高阶要么已检验，要么恒零。到这里积分条件在 $y_e,X_T$ 坐标上已经对角化，整数生成格在同样坐标上就是各系数属于局部环；每个非平凡字符因而恰贡献 $p^{v_p(K_{r,j})}$. 数相补等价类即得 $b_{r,j}$。

**最坏情形也能作为实际覆盖达到。** 定义
\[
 L_r=\operatorname{lcm}_{1\le j\le\lfloor r/2\rfloor} (K_{r,j})_{\rm odd}.
\]
每个整目标的最小倍率的奇部整除 $L_r$。反向，**每个奇数 $d\mid L_r$ 都是一项逐点整数、正切片系数目标的完整最小倍率**（没有额外二因子）。对每个 $p^a\Vert d$ 择一偶集 $T_p$ 使 $p^a\mid K_{r,|T_p|/2}$，取 $x_\eta=c+\sum_{p\mid d}\eta_{T_p}/p^a$，整数 $c$ 大于素因子数。总张数为 $cM$，因为所有字符非平凡，其和为0。$z_Q=+1$ 时所有负侧切片命中为0；在 $z_Q=-1$ 时每个带字符的签名和为 $\pm K_{r,|T_p|/2} z_{T_p}$，可用换元 $\gamma=\eta z$ 到全部平衡签名直接检验，故 $g(z)$ 逐点整数。对每个 $p^a$，其它素因子的贡献是 $p$ 整，而 $\eta_{T_p}/p^a$ 恰有 $p^a$ 分母；简约重数的最小公倍数恰为 $d$。唯一性完成证明。欲使各点覆盖全正、任意大，另加所有切边的足够多整份即可。一般的单位权版本见[另外的构造](UNIT_ARBITRARY_MULTIPLICITY_ZH.md)，本定理不假设这些中心面都单位权。

|维数 $n=q-1$|$K_{r,j}$ 按 $j$|最坏奇倍率 $L_r$|
|---:|---|---:|
|5|2|1|
|7|5, 3|15|
|9|14, 6|21|
|11|42, 14, 10|105|
|13|132, 36, 20|495|

例如七维负八阶面奇部分恰为 $(\mathbb Z/5)^{28}\oplus(\mathbb Z/3)^{35}$，之前的十五倍例子达到这个面的完整**奇**上限。这里没有以此声称普通 Smith 因子的二部分也已求出，五维六阶的完整四倍界另由[专门证明](SEXTIC_SATURATION_ZH.md)给出。

`verify_odd_smith.py` 从各个真实逐点关联列生成0/1矩阵，不用 Walsh 公式判断素有限位秩；寻找模 $p$ 单位主元，清除行列后对剩余块除 $p$，与预测的每个赋值重数比较。
