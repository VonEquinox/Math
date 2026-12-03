# 六坏同高且三种不同原始双对相依：所有高度排除

**结论。** 取 $n≥6$。若 $n+5$ 张极大化实面四重覆盖除原点外的实布尔立方体，且恰有六张二进坏面、六张高度全部相同，则其六个原始掩码**至多有两种不同的非零值**。这里只排三种不同；不排一或两种，也不排六坏高度不全同。前置：[最高层总配对](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B722.md#p-73fea0e9d86396a7)、[三独立的全部高度](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B719.md#p-560905afa357fc88)、[相依高度1、2与三真方向](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B715.md#p-8b249956be8449f6)、[其整数子格余量](SIX_DEPENDENT_SMITH_HALF_ZH.md)。

**为什么不漏四种以上，及三种必各两张。** 六枚同最高原始给一个长度6、每坐标活跃的二元线性码 $C$。[最高层码的跨模8证明](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B722.md#p-73fea0e9d86396a7)给每个奇码字重数 $1\pmod8$，故长度6的奇词只能是单位。若有奇词，偶词全是两个奇词之差，奇词若有三个不同单位便会相加成禁重3；所以全码支撑至多两位，和六位活跃矛盾。因此全码皆偶、对标准点积自正交（在 $\sum\ell_i=0$ 上三次符号 $e_3=\sum\ell_i^3$ 的各平方乘一次系数直接给各基向量互点积0），秩≤3。选码参数基，令 $m_v$ 为每类不同非零线性形式 $v$ 的重数，则 $\sum (m_v\bmod2) v v^\top=0$。秩1、2时全部非零的这些外积独立；秩3时七种非零列的外积唯一线性关系是全七个相加：比三个非对角即 $m_{110}=m_{101}=m_{011}=m_{111}$ 模2，再比三个对角迫三个单位型同奇偶。长度6必缺一种，故所有类型各偶。于是至多3种；3种只能 $2+2+2$。若三种秩3，则按[§104的半整预备](SIX_BAD_THREE_INDEPENDENT_PAIRS_ZH.md)、[§105的高度≥2](SIX_INDEPENDENT_TERNARY_JET_ZH.md)、[§106的高度1](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B719.md#p-560905afa357fc88)全排；若秩2，必为下面的 $A,B,A+B$。这并不排 $6$ 同一种或 $4+2$ 两种，两者也不能据此推断确有覆盖。

只写相依终局。用前页原记号：三个物理原始 $A,B,A+B$，$h≥2$；$U_1,U_2,W$ 是饱和整基的前三对偶，$U_3=cU_1+kU_2+2^t W$，$c,k$ 奇，$t=e-u≥1$、$u≥t$。在整数子格 $L$ 中前两原始对偶基方向乘 $2^t$，第三不缩；以普通坐标 $(x_1,x_2,x_3,\zeta)$ 表 $L$，三归一主行写作 $2^{-u}Z_i$，其中
\[
    Z_1=x_1,\quad Z_2=x_2,\quad Z_3=c x_1+kx_2+x_3.
\]
降模2时 $Z_i$ 是独立变量，且 $m:=x_3=Z_1+Z_2+Z_3$。令
\[
       Q_i= (U_i^{[2]}(Lx)/2)\bmod2.
\]
此为整二次形式，原始平方在 $L$ 模2为0。分子平方中，前两长向的实际系数均含 $2^t$，其平方交项也含 $2^{t+1}$，故除2后 $Q_i$ 完全不依赖 $x_1,x_2$，只依赖 $(m,\zeta)$。必要的真实事实：$Q_1$ 在这个空间的极化**非零**。$L\bmod2$ 到 $E=\ker(A,B)$ 满射，且商两长坐标后无损；必要时改变三线性实枢轴。真实曲率极化正是 $A$ 支撑上的点积；若 $B$ 有 $A$ 外位，可补足 $B$ 校验、保留秩 $|A|-2≥2$；若 $B\subset A$，则 $|A|≥6$，再切一校验秩降至多2，仍非零。更直接，$Q_i$ 的混合极化在上述坐标正是 $U_i(Lx\odot Ly)\bmod2$，与初等点积计算一致。

## 1. $t≥2$ 的最终平衡 e=2t 不可能

前页只剩 $e=2t,u=t,\eta=\max\mathrm{ht}(F_i\circ L)≤t-1$、$v=\max\mathrm{ht}(E_i\circ L)≤t-2$、$h≤2t-1$。记
\[
 d_i=2^{t-2}E_i(L)\bmod2,\qquad p=2^{t-1}F_i(L)\bmod2 .
\]
$p$ 与 $i$ 无关，因为 $F_i-F_j=E_i-E_j$ 低一位（$t=2$ 亦然，各差整）。又
$Q_3=Q_1+Q_2$，因为 $2^{t-1}W^{[2]}(Lx)$ 偶。

将分对三次原式在子格上缩放 $2^{2u+t-2}$，所有可能到达最低层的项为
\[
            \sum_i Z_i^2 d_i+\sum_i Z_i Q_i +p\sum_i Q_i
                                      +Q_F\sum_i Z_i=0.                \tag{1}
\]
逐项审计：$-X_i^2 E_i$ 给第一项，$-2X_i X_i^{[2]}$ 给第二项，$F_iX_i^{[2]}$ 给第三项（真实 $X_i^{[2]}(L)=2^{1-e}Q_i^*$）。$F_i^{[2]}X_i$ 给最后一项，其系数为 $2^{2t-2}F_i^{[2]}(L)\bmod2$。要看这项各 $i$ 皆同且只依赖 $(m,\zeta)$，在实际线性坐标分解 $F_i=\alpha_iU_1+\beta_iU_2+R_i$，$\mathrm{ht}(R_i)≤\eta≤t-1$，$\mathrm{ht}(\alpha_i),\mathrm{ht}(\beta_i)≤h≤2t-1$；前页全局差 $F_i-F_j$ 高≤$h-2$，故 $2^{2t-1}\alpha_i$ 及 $2^{2t-1}\beta_i$ 分别同余，得到 $Q_F$ 为 $Q_1,Q_2$ 的固定线性组合（$h<2t-1$ 则为零）。剩下 $F_i X_i E_i$ 高≤$3t-3$；$P_F$ 的纯三普通余积高≤$3t-3$、带物理平方幂双余交项高≤$\eta+h-1≤3t-3$，都严格低于 $2u+t-2=3t-2$。这些估计在 $t=2$ 仍严格。

因 $\sum Q_i=0$，(1) 化为共同式
\[
                  \sum_i Z_i^2 d_i+\sum_i Z_i(Q_i+Q_F)=0.             \tag{2}
\]
写 $Q_i=r_i(\zeta)+m l_i(\zeta)+a_i m^2$，对 $Q_F$ 同写。比较 $Z_i Z_j\zeta_b$（两个不同 $i,j$）：只有 $Z_i m(l_i+l_F)+Z_jm(l_j+l_F)$ 可贡献，故 $l_i=l_j$。又 $Q_3=Q_1+Q_2$，于是三个 $l_i$ 必全0。比较 $Z_i\zeta_b\zeta_c$（也包括 $b=c$），得每个 $r_i=r_F$，同样三者全0。因而 $Q_1=a_1m^2$ 极化为0，违反真实物理点积。证毕。

## 2. $t=1$ 的两个小边界也消去

前页令 $h≤2$、$e≤2h≤4$，于是只须 $u=e-1=2$ 或3（$e≤2$ 已独立排除）。$\mathrm{ht}(F_i(L))≤1$；$F_i^{[2]}(L)$ 高≤1，因全局最高2的真和原始已在 $A,B$ 张成。$Q_3=Q_1+Q_2+m^2$，此处多出的 $W^{[2]}(L)\bmod2=m^2$ 不可漏。

先缩放 $2^{2u}$ 取模2：物理跨幂 $2^{u+1}Z_iX_i^{[2]}(L)=2Z_iQ_i^*$、$2^{2u}F_iX_i^{[2]}(L)=2^u F_i(L)Q_i^*$ 皆偶，$2^u F_i^{[2]}(L)Z_i$ 亦偶，$2^{2u}P_F(L)$ 偶。因此三独立平方给 $E_i(L)$ 皆偶。遂 $P=2F_i(L)\bmod2=\bar H_1(L)$，且 $F_i(L)-F_j(L)$ 偶。$P$ 只依 $(m,\zeta)$，因 $H_1$ 整而物理两长向含2。写 $d_i=E_i(L)/2\bmod2$。再除2模2：$u=3$ 时仅 $\sum Z_i^2d_i+\sum Z_iQ_i=0$；$u=2$ 时另有
\[
           P\sum Q_i + Q_F\sum Z_i +P^3,\qquad
        Q_F=2F_i^{[2]}(L)\bmod2.
\]
$Q_F$ 与 $i$ 无关（全局高度2的三真和彼此差整），且不依长坐标，因为真实 $2F_i$ 高至多1、实际长向系数2使平方及交项均含4。$P^3$ 来自 $8P_F$ 的纯三个半余积；其余最多高2。$F_iX_i E_i$ 缩放除2后仍偶。

在 $u=2$ 情形，令三个 $Z_i=0$ 得 $P|_{m=0}=0$，所以 $P$ 为0或 $m$。$\sum Q_i=m^2$，故 $P\sum Q_i+P^3=0$，同样化成 (2)。$u=3$ 则直接取 $Q_F=0$。此时 $Q_3=Q_1+Q_2+m^2$ 使 $r_3=r_1+r_2, l_3=l_1+l_2$ 仍不变，故相同的两组独立系数比较又迫 $Q_1$ 只能是 $a_1m^2$，矛盾。全部高度闭合。
