# 恰六个偶分母时，至少五个分母被4整除

**定理（限定在恰六坏）。** 在所研究的极大化 $n+5$ 张真实超平面四重非零覆盖中，若恰六行归一分母为偶，则其中**至少五行**的分母被4整除。结合此前 $n\ge17$ 至少六坏的定理，这是对于恰取最低坏行数的严格必要条件；绝非全维 $f(n,4)=n+6$ 的证明。

0、1、2、3枚较高已由[前方证据链](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B719.md#p-a47ca259f9a0cbfb)及唯一三行最高三积排除；恰四张若同高见[全同高整族](SIX_FOUR_QUARTER_SPLIT_FINAL_ZH.md)。其余由[双顶同原始](SIX_FOUR_MIXED_COMMON_AND_TIED_TOP_ZH.md)、[相邻双对的唯一余形](SIX_FOUR_MIXED_ADJACENT_QUARTET_ZH.md)只剩 $(a,a,c,c,1,1)$，$a=c+1$，$c\ge4$。在该页尚存的(i)中，顶对是 $X=U/2^a,\ mX+B$，$v_2(1+m)\ge c-1$、$B$ 全局至多半整。后一点成立因选枢轴精确斜率后 $B$ 不含被消去的物理变量。次顶对是 $2uX+Z',2vX+S'$，$u,v$ 奇；$Z',S'$ 在真面仍各高 $c-1$ 且首式一致。**更要紧的是**真 $U=0$ 上 $Z'+S'$ 的 $c-2$ 层 $r$ 绝不为零：一阶曲率为 $Q=z^2+L'r$ 且真实非零极化。若 $r=0$ 即成平方。

把三个真实配对和分别记为 $F_1,F_2,F_3$。全域有
\[
 \mathrm{ht}(F_1)\le2\quad((1+m)X+B),\qquad
 \mathrm{ht}(F_2)\le c-1\quad(\text{两个相同原始的真 }c\text{ 阶行}),\qquad
 \mathrm{ht}(F_3)\le1.
\]
$h$ 为好行和根权；$E_i=h_1-\sum_{j\ne i}F_j$。以下**回到原全域**，不降到枢轴子格。按[准确三对恒等式](https://github.com/VonEquinox/Math/blob/85be6839926e0b1eec27618f212fba5f1f9d1f49/research/open-problems-2026-11/clifton4/portal/proofs/%E5%8D%B701.md#p-bba246b02fe971f5)，清 $2^{2a}$ 后，上顶主行为 $U/2^a$ 的对贡献
\[
    (2^a F_1U-U^2)E_1-2UU^{[2]}+2^a(F_1U^{[2]}+F_1^{[2]}U).
\]
其 $-U^2E_1$ 以外全整：特别 $\mathrm{ht}(F_1 E_1)\le2+(c-1)=a$。次高对同形（以 $c,N,F_2,E_2$ 取代 $a,U,F_1,E_1$），另乘 $2^{2(a-c)}=4$；因 $\mathrm{ht}(E_2)\le2$，$4 N^2 E_2$ 整，$\mathrm{ht}(F_2 E_2)\le c+1<c+2$ 亦保证其它项整。低对另乘 $2^{2a-2}$，$\mathrm{ht}(E_3)\le c-1$ 足够；纯三对和部的最大高度≤$2+(c-1)+1=c+2<2a$（物理幂交只用两行，不增高度）。故唯一可能负估值项为 $-U^2 E_1$，必须整。$U$ 原始，约去 $U^2$ 得 $E_1$ 整，遂 $F_2=h_1-F_3-E_1$ **在全物理域至多半整**。

然而在精确真面 $U=0$，$F_2=Z'+S'$ 恰高 $c-2\ge2$。奇枢轴整系数替换不能把全域至多半整的线性式变成四分母或更高，矛盾。这最后一步联合了原全域的三对容量与物理零面的次首曲率，不假定两低之和是极大面。至此恰四较高全排。
