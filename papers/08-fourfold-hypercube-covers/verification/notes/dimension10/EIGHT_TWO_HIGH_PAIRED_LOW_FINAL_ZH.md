# 八偶双四：六个低原始若能成对，则不可能

承接[两高同原始](TWO_QUARTER_DISTINCT_FINAL_ZH.md)及[两高模4项目一致](TWO_QUARTER_COMMON_PROJECTIVE_ZH.md)。六低成三对，原始掩码 $A_i$，真实行为 $W_i/2,F_i-W_i/2$，$F_i$ 二进整；高两行原分子 $U,V$（右端4）、共同掩码 $H$。截断乘积 $J$ 只收根权、好面、六低；$J_1$ 偶、$K=4J_2$、$Z=4J_3$ 整（最低 $e_3$ 的三对原始形式0）。写 $f_i=\bar F_i$、$S=\sum A_i$，则 $\bar K=S^2$。下证，无论三低对是否独立、是否同型，皆不可能；环境维数不限。

**反号 $V\equiv-U\bmod4$ 不可能。** 高对和 $F_0=(U+V)/4$ 整，低对和亦整。四对全折成 $F_i$ 并用[任意对数准确式](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B701.md#p-bba246b02fe971f5)，高对的展开是
$$(4F_0U-U^2)E_0-2UU_2+4(F_0U_2+F_{0,2}U),\quad E_0=h_1-\sum_{i=1}^3F_i=J_1.$$
三低对展开各额外乘4，折后纯项 $16P_F$。$E_0$ 偶，上式除2模2使 $\overline{E_0/2}=H$。再取三个相异物理标号的系数、除4模2：$-U^2 E_0$ 给 $H_aH_bH_c$（$E_0=2U+4R$，$-2U^3$ 的三异系数除4等 $-3$ 个单位积）；$4F_0UE_0$ 因 $E_0$ 偶，三低对只余平方×一次无三异，含物理二次幂也无三异，$16P_F$ 偶。于是任三异均 $H_aH_bH_c=0$，违每高原始至少4真标签。每组三枚可选其外一参考。

**同号 $V=U+4D$，先拿到一个真实横向二次。** 把[准确双高式](TWO_HIGH_QUARTER_PARTNER_ZH.md)以 $a=b=2$ 在普通全域 mod8 展开：
$$0\equiv4Z-2UK-4DK+U^2J_1+2UU_2+4(UD_2+DU_2)\pmod8.\tag{1}$$
三低对给 $e_3$ 首位0，故 $Z$ 整。先除2模2得 $HS^2=H^2(\overline{J_1/2}+H)$，因此 $S=\epsilon H,\ \epsilon=0$ 或1，同时可写
$$K=\epsilon U^2+2R,\qquad J_1=2(1-\epsilon)U+4L.$$
再以 $B_U=(U_2+U^2)/2$（整二次）代(1)，消尽被4整的首项、除4模2：
$$\bar Z=H(\bar R+\bar B_U+\bar D^2)+H^2\{\bar L+(\epsilon+1)\bar D+\epsilon H\}.\tag{2}$$
在真 $U=0$，$\bar B_U'=Q_H$，箭头撇是 $H=0$ 上限制。

**除 $H$ 后哪些项有真正的极化？** 折三低对，将 $4J_3$ 模2直读，$\bar Z=\sum_i A_i^2 f_i$：第 $i$ 对给平方乘 $h_1-\sum_{j\ne i}F_j$ 的余，因 $J_1=h_1-\sum F_i$ 偶，此余恰 $f_i$。由(2) $H\mid\bar Z$。取线性坐标 $H=x$，写 $A_i=a_i+\alpha_i x,f_i=b_i+\beta_i x$，$a_i,b_i$ 不含 $x$。则
$$\sum a_i^2 b_i=0,\qquad (\bar Z/H)'=\sum_i\beta_i a_i^2\quad\text{为平方}.$$
$\sum a_i=0$。若 $a_i$ 秩2，它们恰 $a,b,a+b$，(首式)使三个 $b_i$ 相等。若秩1，恰两个非零 $a_i$ 同为 $a$，相应两个 $b_i$ 相等。秩0自明。每案都有 $\sum a_i b_i=0$。

折三对得 $K\equiv-\sum W_i^2+2\sum F_i W_i\pmod4$。在真 $U=0$ 上 $R=(K-\epsilon U^2)/2$，故
$$\bar R' = \overline{\sum_i(\pi W_i)^2/2}+\sum_i a_i b_i.$$
后一和已零；前者只取 $a_i$ 的任何整提升来算，因为改一次提升2单位使平方变4整。若秩2，就是 $a^2+b^2+ab$（第三形式取 $a+b$）；若秩1就是 $a^2$，秩0为0。由(2)先消 $H$ 再限制，$Q_H=\bar R'+(\bar Z/H)'+(D')^2$。所以秩0或1时 $Q_H$ 极化零，不行。秩2时其极化恰为 $a,b$ 的非退化对称交叉，物理秩公式 $|H|-2$ 强迫 $|H|=4$。任何 $H$ 外单标签都在真实点积的根，故 $a,b$ 及第三低形对该标签皆0；所有三个实际 $A_i$ 支撑均包含在这四个物理标签中。每个本原半行至少四标签，所以 $A_1=A_2=A_3=H$，却使限制秩0，最终矛盾。

故六低不能成三对。余下的类型是 $A,A,B,A+B,C,A+C$，$A,B,C$ 独立，高原始均为 $A$：由[低 $e_2$ 分类](TWO_HIGH_QUARTER_PARTNER_ZH.md)及[两高公共模4公式](TWO_QUARTER_COMMON_PROJECTIVE_ZH.md)，反号要求平方、同号要求平方/分解/二维各向异性。六位偶码若 $e_2$ 分解或只依赖二变量且极化秩2，与前页同样秩≤3（在极化根上为0，不能含六个1）；对 $r\le3$ 的余三码表，非成对分解唯一为 $(1,1,2,3,4,5)$，且没有各向异性二维模型。此时因子和是 $A$，即高原始。未在本页排最后一形。

整数配对抽项复算：`python3 ../../dimension10/verify_eight_paired_transverse.py`，600次用未折叠的完整八个实体因子生成两种 $\epsilon$ 的横向系数。
