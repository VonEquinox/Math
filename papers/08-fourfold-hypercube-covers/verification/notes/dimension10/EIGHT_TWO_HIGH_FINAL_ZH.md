# 八偶、恰两张分母被4整：最后非成对的六个半行也排除

前置：[两高仅双四分](TWO_EIGHTHS_FINAL_ZH.md)、[两高同原始](TWO_QUARTER_DISTINCT_FINAL_ZH.md)、[三低双对的排除及仅余类型](EIGHT_TWO_HIGH_PAIRED_LOW_FINAL_ZH.md)。于是可在整数局部环中写两高为 $U/4,(U+4D)/4$，六低的规范分子（分母2）为
$$W_1=U+2E_1,\quad W_2=U+2E_2,\quad W_3=M,\quad
 W_4=U-M+2E_3,\quad W_5=N,\quad W_6=U-N+2E_4.$$
$H=\bar U,B=\bar M,C=\bar N$ 线性独立，$e_i=\bar E_i,d=\bar D$，$T=B+C$。$h$ 收好行和根权，$J$ 再乘六低，$K=4J_2,M_3=8J_3$，$P=\bar K=T(H+T)$、$\bar M_3=e_3(\bar W)=\mathrm{Sq}(P)=HP$。$J_1$ 偶，$\sum W_i=4U+2\sum_i E_i$，故全域 $\bar h_1=\sum_i e_i$。物理幂 $U_2=\sum U_j z_j^2$，$Q_H=(\pi_U U_2/2)\bmod2$ 是不可为平方的真曲率。

**先真消元得两个低对和的奇偶。** 在真 $U=0$，两高因子乘积在三次前是
$$1-D-(\widetilde Q+D_2)-(U_3+2D_3-D\widetilde Q/2),\quad \widetilde Q=\pi U_2/2.$$
两个单低 $(U+2E_i)/2,i=1,2$ 的三次前都整。后四低折成两对：普通对和整线性值分别是 $E'_3,E'_4$，对和二次值 $\widetilde Q+\pi E_{3,2},\widetilde Q+\pi E_{4,2}$ 也整。折后纯三次的高至多1。用[真实配对完整三次式](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B701.md#p-bba246b02fe971f5)乘4后直接模2，唯余
$$(B')^2(d'+e'_3)+(C')^2(d'+e'_4)=0.$$
例如首低对外部普通一次系数的模2为 $\bar h_1+d'+e'_1+e'_2+e'_4=d'+e'_3$，次对同理。$B',C'$ 在 $H=0$ 独立，两个平方无一次系数关系，故全域有常数 $s_3,s_4\in\mathbf F_2$ 使
$$ e_3=d+s_3H,\qquad e_4=d+s_4H.\tag{1}$$
这里小写 $e_3,e_4$ 专指独立整数误差 $E_3,E_4$ 的首形，与基本对称多项式区分。

**再从全域读出刚刚消掉的横向位。** 在完整双高三次式模8，类似前页但不再假定 $4J_3$ 整：
$$0\equiv2M_3-2UK-4DK+U^2J_1+2UU_2+4(UD_2+DU_2)\pmod8.$$
先除2模2，$\bar M_3=HP$，故 $J_1=2U+4L$。由于 $M_3-UK$ 整且偶，令 $R=(M_3-UK)/2$。再除4模2，记 $B_U=(U_2+U^2)/2$，得
$$\bar R=dP+H\bar B_U+H d^2+H^2(\bar L+d).\tag{2}$$

**$R$ 由实际六行整数多项式独立求一遍。** $K\equiv e_2(W)\pmod4$，因其余二次项为 $-2h_1\sum W_i-2\sum(W_i)_2$，两和都偶。且
$$M_3\equiv -e_3(W)+2h_1 e_2(W)+2\sum_{i\ne j}W_i(W_j)_2\pmod4 .$$
最后的无系数2余式为 $\sum \bar W_i^3=HP$（低码总和0）。先取整基形 $v=(u,u,b,u-b,c,u-c)$。直接计算
$$\frac{e_3(v)+u e_2(v)}2
=5u^3+2u^2(b+c)-2u(b^2+c^2)\equiv u^3\pmod2.$$
把四个整误差加回：分子 $e_3(W)+Ue_2(W)$ 在第 $i$ 位偏移 $2E$ 所引起的除2变化为 $\bar E(P+\bar W_i^2+H\bar W_i)$。收四项并用 $\bar h_1=\sum e_i$ 消去 $P\sum e_i$，得到第二个准确公式
$$\bar R= H^3+HP+ e_3 B(B+H)+e_4 C(C+H).\tag{3}$$
由(1)，两个含 $d$ 的项合为 $d(T^2+HT)=dP$，与(2)首项相同。比较(2)(3)，消去原始一次 $H$，最后才真限 $H=0$，便有
$$ Q_H=P'+(d')^2+s_3(B')^2+s_4(C')^2.$$
但是 $P'=(B'+C')^2$，右边是**完全平方**，与极大真实四分面的非零极化（秩 $|H|-2\ge2$）矛盾。

所以八偶恰两高完整排除，任意维数成立。与[七偶双高完整排除](SEVEN_TWO_HIGH_FINAL_ZH.md)合并，十维十五面反设仅余两个高度型：七偶中 $1^3 2^4$，或八偶全 $1^8$；仍没有排尽这最后二型或决定 $f(10,4)$。

完整卷积回算：`python3 ../../dimension10/verify_eight_two_high_final.py` 检验720个全域/真限整数三次射流、六行的 $e_2,e_3$、两份横向余式与六位各向异性分类。
