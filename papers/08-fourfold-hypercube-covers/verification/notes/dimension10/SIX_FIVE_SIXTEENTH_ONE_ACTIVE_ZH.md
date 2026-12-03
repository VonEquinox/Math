# 唯一有限高度模式：(16,16,16,16,8,2) 的普通半余必须出自最后一张

沿[§152](SIX_FIVE_SMALL_FOUR_LOW_TWO_ZH.md)，高次序 $e=4,u=3,t=v=1$，真实长方向 $X=U/16$，短方向 $Z=N/8$；四顶首模4分对，次原始 $B$ 为共同四奇掩码 $A$ 中一对。双真普通余 $(0,Y,0,P,V,H)$ 中 $V$ 属第五张、$H$ 属第六张；二者恰一者非整，其高度1、原始 $\lambda$ 等于 $Q_A|_M$ 的平方根。至少两个外真实标号 $i\notin A$ 有 $\lambda(e_i)=1$。下面排掉 $V$ 半、$H$ 整；$H$ 半时给条件而不认定排除。

## 两方向及有限表

如[五坏末页](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B707.md#p-72200c0ef5f302e5)第1,3,4节，两跨行在四真奇枢轴处模4系数比有两种；任一指定奇比 $g=1,3$ 都可选作首枢轴。$C=(1,1,g,g,2,0)$ 模4，$K=(0,k,1,t,l,0)$ 模4，$k,l$ 偶，$t$ 奇。$E_C=e_2(C)=2\pmod4$, $I=\sigma_C\sigma_K-C\cdot K\equiv0\pmod4$。用 $D=\partial_Z-I/(2E_C)\partial_X$ 准确消去主 $\pi X^{[2]}$。$D$ 的普通余代入由真二阶 Hasse 准确解 $Y=b_5V+b_6H+Y_0$, $P=c_5V+c_6H+P_0$，四系数奇，$Y_0,P_0\equiv\pi h_1\pmod4$。与前引文一样，两个方向的二阶物理修正至少4整，即使乘半余亦在相应误差界：短方向上的 $U(z_Z)=0$，所以 $U(z_Z^{[2]})$ 偶，$a_i(w_Z^{[2]})$ 至少8整；好方向含8，交叉中 $2I X(\zeta\odot w_Z)$ 4整。于是斜率常矩阵模4为未经平方修正的 $e_2(C_{-i}),e_2(K_{-i})$。纯二元三次四项皆8整：两短一长平方项的最小 $2^{2u-e}=4$ 还乘刚才的偶数，二长一短及好方向至少8整。第六真实 $C_6$ 模8为0，$K_6$ 模8为0**或4**。

[完整整数斜率回放](../../dimension10/verify_six_five_sixteenth_final_slopes.py)：两个 $g$ 各2048设置、各32个通过约束。记 $i=5,6$，$\rho_{T,i}$ 为 $B_{2,T}$ 的普通 $V$ 或 $H$ 系数，$L_{T,i}$ 为普通一阶式中该余乘 $\pi h_1$ 的总系数，$\alpha_{T,i}$ 为其普通平方系数。公式为
\[
 \rho_{T,i}=\eta_2 b_i+\eta_4 c_i+\eta_i,\quad
 L_{T,i}=\rho_{T,i}-\theta_{24}(b_i\tau+c_i\beta)-\theta_{2i}\beta-\theta_{4i}\tau,
\]
$\eta_j=\sigma_T-T_j,\theta_{ij}=\sigma_T-T_i-T_j$；$(\beta,\tau)=(1,1)\bmod4$。$\alpha$ 直接把 $(0,b_i,0,c_i,\mathbf1_{i=5},\mathbf1_{i=6})$ 代入 $\sum_{j<k}\theta_{jk}t_jt_k$。完整表给
- 两方向 $VH$ 系数皆4整；两方向 $L_{T,5}$ 都4整、$L_{T,6}$ 都偶。
- $g=1$ 时 $\rho_{C,5}=2,\rho_{C,6}=0\pmod4$，$g=3$ 时相反；两个 $\rho_{K,i}$ 均奇。
- 令 $r=I/(2E_C)$，$\epsilon=(L_{K,6}-rL_{C,6})/2\bmod2$，$\alpha=\alpha_{K,6}-r\alpha_{C,6}$；则 $(\epsilon,\alpha\bmod4)$ 仅 $(0,0),(1,2)$，各16。两者取值只需 $r\bmod2$，因 $L_{C,6}$ 偶且 $\alpha_{C,6}$ 恰2模4。

## 排去第五张给普通半余

若 $V$ 半、$H$ 整，选 $g=1$。双向的 $VH$ 乘4整、$H\pi h_1$ 乘偶、$V\pi h_1$ 乘4整，皆在0层以下。余纯整二次 $Y_0P_0,Y_0\pi h_1,P_0\pi h_1,H^2$ 在0层是零极化平方；$-\sigma_T\pi h_2$ 偶。两个物理方向的几何变化在0层给 $\lambda(\zeta_j+\zeta_h)+\lambda\zeta_h=\lambda\zeta_j=\lambda z_p$：这里 $j$ 是第一真奇枢轴，$h$ 是 $B$ 中短枢轴，$p$ 是 $A\setminus B$ 另一标号。确因 $B_{2,X}\bmod2=\lambda$、$2B_{2,Z}\bmod2=\lambda$，$Y_0,P_0$ 向长系数的同奇偶相消。其余好方向以及物理三次导数据前引五坏第4节都偶或无极化（各余高≤1、$2v-u=-1$），全物理余方幂是自由坐标对角型。
剩余精确二次只需 $\pi Z^{[2]}$、准确 $V^2$ 和自由对角。取外 $\lambda$ 奇的一个 $x=e_i$，用另一外奇、$p$、$B$ 另一内标号取与 $x$ 支撑不交的 $y$，准确使 $q(y)=(2V)(y)=0,y_p=1$（模2单位子式）。$q$ 是短真枢轴的线性式，故两方向将那三种精确二次的极化全杀尽，但 $\lambda z_p$ 给1。矛盾。

## 若最后真实半行给半余，其余仍只是一条必要条件

现在 $V$ 整、$H$ 半。选 $g=3$，长、短几何极化仍给 $\lambda z_p$。与前段的唯一差别为 $H\pi h_1$ 在0层可能给 $\epsilon\lambda p'$，$p'=\bar{\pi h_1}$。若 $\epsilon=0$，仍用上段两外位并令 $H(y)=0$，排除。因而 $\epsilon=1,\alpha=2\pmod4$。在不含 $B$ 的另外一枚自由位 $r_0$ 的不同自由坐标 $i,k$ 上，准确 $D$ 式的短曲率系数 $2E_K-I^2/(2E_C)$ 恰含一个2；由于 $q_i,q_k$ 均偶，极化 $2\big(2E_K-I^2/(2E_C)\big)N_h q_iq_k/8$ 模2为0。各对角项也无交叉；$\alpha H^2$ 的 $i,k$ 交叉为 $\lambda_i\lambda_k$。所以
\[
 \lambda_i(z_p+p')_k+\lambda_k(z_p+p')_i=\lambda_i\lambda_k\quad(i\ne k,\ i,k\ne r_0).
\]
三个不同外 $\lambda=1$ 不可能，因为相应三个二元好奇偶数须两两相反。参考若是外奇，可重选一个不同参考测试任三给定；当 $n\ge17$ 显然可行。每张四奇真实极大高行至少有两个次奇外标号，故**恰两枚**，其 $p'$ 外单标号资格相反。这里仍未排去 $H$ 半的所有解，更未排六张皆4整。
