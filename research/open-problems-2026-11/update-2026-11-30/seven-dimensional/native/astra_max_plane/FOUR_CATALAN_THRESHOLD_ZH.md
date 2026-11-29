# 四维受保护多项式：第一次做到低于 2k 次恰在 k=20

[原问题：Sauermann–Wigderson §4.1，p.18](https://www.ias.edu/sites/default/files/SauermannWi_Polynomials.pdf#page=18)。$p_4(k)$ 是实四元多项式在原点非零、在其余15个四维布尔顶点至少 $k$ 重消失的最小总次数。以下是**多项式**定理，不要求分解为线性因子，故并非四重超平面覆盖猜想。

\[
 p_4(k)=
 \begin{cases}
 4,5,7,9,11,&k=1,2,3,4,5\text{ 依次};\\
 2k,&6\le k\le19;\\
 2k-1,&20\le k\le39;\\
 78,&k=40.
 \end{cases}
\]
所以 $39/20$ 是固定四维受保护极限斜率的一个上界，现有[双 Cayley 联合容量下界](08-polynomial-grid-01.md#item-c60e3a978910)为 $65/34$（更早的[全维限制递推](08-polynomial-grid-01.md#item-a38b8742e6f4)只给 $19/10$）；没有声称精确斜率已知。

## 一、有限 jet 的白分支刻画

仿射换元 $u_i=1-2x_i$，白点 $u_i=1$。设 $y_i=(1-u_i^2)/4$，$B=\mathbb Q[y_1,\dots,y_4]/(y_1,\dots,y_4)^k$，$s_i=\sqrt{1-4y_i}$ 为在 $B$ 中具有常数1的唯一平方根。每个符号点附近 $u_i=\epsilon_i s_i$ 是非奇异形式局部坐标（$dy_i/du_i=-u_i/2\neq0$）。在全部16点的 $k$-jet 商（每处保留总阶小于 $k$）中，每个普通多项式唯一表示为
\[
 F=\sum_{S\subseteq[4]}u_S f_S(y),\qquad f_S\in B,\qquad u_S=\prod_{i\in S}u_i.
\]
不先取商时这些单项 $u_S y^\alpha$ 在普通多项式环中就给出基：首项指数 $2\alpha+\mathbf1_S$ 两两不同，全部指数均恰有一对应。截去 $|\alpha|\ge k$ 不会增加总次数。换到16个符号分支时，这就是可逆的符号 Walsh 变换，再给每列乘单位 $\prod_{i\in S}s_i$；因而不存在遗漏的 jet。普通总次数界 $D$ 恰要求每个非零项 $|S|+2|\alpha|\le D$；若已有等价普通低次式，其截断后的此标准代表也低次。

只有白分支容许有值（**并且白点常数必须非零**）当且仅当存在 $P\in B$、$P(0)\ne0$，使
\[
 f_S=P\prod_{i\notin S}s_i .
\]
事实上 Walsh 反演迫每个 $f_S\prod_{i\in S}s_i$ 相同，把此公共值除以 $\prod_i s_i$ 即 $P$。反过来代入任一非白符号，$\sum_S\epsilon_S=0$；白分支的常数是 $16P(0)$。各公式在有理数上；实解有非零常数则同比归一常数为1后，是有理系数线性系统的实解，必有有理解。

## 二、从原始方程得到完全等价的 Catalan 小矩阵

置 $L=k-1,D=2k-1=2L+1$。$|S|=4,3,2,1,0$ 五种标准系数的 $y$ 次数上限依次为 $L-2,L-1,L-1,L,L$。令
\[
 h_i=s_i-1=-2\sum_{m=1}^L C_{m-1} y_i^m,\qquad
 C_j=\frac{1}{j+1}\binom{2j}{j}.
\]
因此保留且仅保留以下约束：
\[
 \deg P\le L-2,\qquad [P h_i]_L=[P h_i h_j]_L=0\quad(i\ne j),\qquad P(0)\ne0 .
\]
这里 $[\ ]_L$ 为总次数 $L$ 的齐次部分。代入角条件后没有其他层；例如 $P(1+h_i)(1+h_j)$ 顶层仅剩 $P h_i h_j$。

定义 $q_\alpha=C_{L-|\alpha|-1}[y^\alpha]P$。单轴方程 $[P h_i]_L=0$ 恰说所有固定 $\alpha_{-i}$ 的 $q_\alpha$ 合计为0（末坐标由总次$L$决定）。所以 $Q(y)=\sum q_\alpha y^\alpha$ 满足 $Q|_{y_i=1}=0$，亦即
\[
 Q=\left(\prod_{i=1}^4(1-y_i)\right)R(y),\qquad \deg R\le L-6,\qquad R(0)\neq0.
\]
各因子互素；有理反向按同一非零 Catalan 数逐项相除，即恢复满足所有单轴条件的 $P$。若 $L-6<0$ 则立即不可能。可平均四个普通坐标的置换，不改变白常数或次数，故只需 $R$ 的对称单项式轨道；不要求任意待排多项式预先对称。又仅须测试两轴 $(1,2)$，所有其他由置换得到。对每个 $|v|=L,1\le v_1\le v_2,v_3\le v_4$，矩阵行是
\[
 \sum_{r=1}^{v_1}\sum_{s=1}^{v_2}
 \frac{C_{r-1}C_{s-1}}{C_{r+s-1}}\,
 [y^{v-r e_1-s e_2}]\!\left(R(y)\prod_i(1-y_i)\right)=0.
\]
若前两坐标之一为0，行恒为零。各行分别清分母、约公因子，用无舍入的整数计算。现在白值条件恰为 $R(0)\ne0$，这给出必要且充分的单矩阵测试。

## 三、负证书、正证书与精确值

* $k=7,\ldots,19$ 各矩阵的列数依次为 $1,2,4,7,12,18,27,38,53,71,94,121,155$。用素数100003的消元逐一得到同秩的满列非零子式；在 $\mathbb Q$ 上列秩不可能更小，故连非零 $R$ 都没有。$k=6$ 由 $\deg R<0$ 排除。指令：在工作根目录运行 **python astra_max_plane/four_catalan_fast.py 7 19**。其中 $k=19$ 有266个非零行、155列；另用[无模有理消元](../programs/08-polynomial-grid-01.md#item-9ef4f541a968)独立获得相同结论。
* $k=20$ 有310行194列，末常量可非零。模计算及 $p$ 进提升**只找候选**，随后将[有理系数证书](../evidence/objects-08-polynomial-grid-01.jsonl#L1)逐行整数回代全过。176个非零的 $R$ 轨道便描述全部39次四元式，不必抄写上万项。
* **独立整体验证**不使用 Catalan 两轴方程或矩阵生成器：[标准库程序](../programs/10-general-tools-02.md#item-a1a32d9f4092)，指令 **python astra_max_plane/verify_four_catalan_witness.py**。从文件重建 $P$ 以及全部16个标准系数块，逐项检查普通总次数最高为39；然后将 $u_i=\epsilon_i s_i$ 展开到每个完整截断级数，对15个非白分支每个检查 $\binom{23}{4}=8855$ 个系数全零，对白分支检查常数为 $35822549171356546688262186449436000\ne0$。[日志](../evidence/verification_logs-02.jsonl#L18)。
* $k=6,\ldots,11$ 各自有公开可验的 $2k$ 度[普通坐标系数](certificate_examples/)，文件前缀 jeps_r4。$12\le k\le19$ 将六重构件与 $k-6$ 重构件相乘即可。$k\le5$ 用[普通 Hasse 矩阵](../programs/10-general-tools-01.md#item-37aded566e7d)检查相邻的可行与不可行次数，该组原矩阵不依赖 Catalan 归约。也可用 Alon–Füredi 得 $k=1$、Sauermann–Wigderson 在本维适用的$k=2,3$。
* $k=20$ 若有次数 $D\le38$ 的解，齐次化为非零白值的五元齐次式。因 $D F(\mathbf1)=\sum_i(\partial_i F)(\mathbf1)\ne0$，至少一个偏导白值非零。它在每个非白点仍至少19重，次数至多37；反齐次化与已证 $p_4(19)=38$ 矛盾。故20重最低正是39。

计算机辅助部分只用于这些明确有限的矩阵和正构造。将 39 次20重复用，得到 $\lim_k p_4(k)/k\le39/20$，存在性由乘法次可加保证；这不是对任意高重数的闭式。

## 四、通用的逐阶提升与第二道门槛

在布尔符号坐标定义
\[
 V=\frac12\sum_i u_i(u_i^2-1)\,\partial_{u_i}.
\]
每个符号点 $u=\epsilon$ 处 $V$ 的线性部分恰 $(u-\epsilon)\cdot\nabla$。所以若 $F$ 已 $k$ 重，$(k-V)F$ 抵消 $k$ 次首项，重数至少 $k+1$。在白点，$(k-V)F(\mathbf1)=kF(\mathbf1)\ne0$；总次数增加至多2。因此任意维、全部 $k\ge1$，
\[
 p_n(k+1)\le p_n(k)+2,\qquad 2k-p_n(k)\text{ 随 }k\text{ 单调不减}.
\]
此为有符号多项式操作，不保持抽头非负。它把 $k=20$ 的 1 次节省传到**此后每个**重数。

若测试 $D=2k-2$，第一节之同样推导给 $\deg P\le L-2$；$P h_i$ 的 $L,L-1$ 两级必须均为零，$P h_i h_j$ 和 $P h_i h_j h_\ell$ 仅校验 $L$ 级。设 $m=L-|\alpha|\ge2$，此时用
\[
 q_\alpha=\frac{C_{m-1}}{2m-3}p_\alpha.
\]
两种单轴约束等价于各坐标纤维上 $\sum(2m-3)q_\alpha=\sum m q_\alpha=0$：因为 $C_{m-2}/C_{m-1}=m/(4m-6)$。纤维上 $m$ 是该坐标的一次式，所以 $\sum q_\alpha=\sum\alpha_i q_\alpha=0$，即 $Q(y)=\prod_i(1-y_i)^2 R(y)$、$\deg R\le L-10$。其逆同样成立。于是只需 $h=2,3$ 各一个对称标签类，遍历 $|v|=L$、前 $h$ 个坐标均正且各组内排序，行是
\[
 \sum_{1\le r_i\le v_i\ (1\le i\le h)}
 (2m-3)\frac{\prod_{i=1}^h C_{r_i-1}}{C_{m-1}}
 [y^{v-\sum r_i e_i}]Q,\qquad m=\sum_{i=1}^h r_i .
\]
[程序](../programs/08-polynomial-grid-01.md#item-157eda2619e3) 直接生成全部此类行。$k=30$ 的1830行609列矩阵模100003有满列非零子式；故不可能有58次解。用上述提升算子，若 $20\le j\le30$ 有 $2j-2$ 次解，就可升到30重复现58次，矛盾；而 $k=20$ 的39次解逐阶升可得 $2j-1$ 次。因此至少此区间 $p_4(j)=2j-1$。[复验日志](../evidence/verification_logs-02.jsonl#L15)。更远参数以最终可重放证书为准，模数上的“容许”绝不直接作为有理正例。


**第二门槛的最终结果。** 重数 39、次数 76 的完整单项式矩阵为 4051 行、2157 列。素数 100003 的逐列整数消元、以及素数 100019 的分块整数消元均给满列秩 2157，故真实 76 次式不存在。分块乘法只在每个浮点精确整数乘加的界严格小于 $2^{53}$ 时使用，余数取模后重置；它不是近似秩判定。[逐列结果](../evidence/verification_logs-02.jsonl#L15)，[第二素数、分块结果](../evidence/verification_logs-02.jsonl#L37)。第二条命令：**OPENBLAS_NUM_THREADS=1 python astra_max_plane/fast_exact_modblock.py 39 100019**。

因 $2k-p_4(k)$ 单调，20至39每项均精确为 $2k-1$。40重78次取20重39次正例平方；若能77次，齐次偏导会给39重76次，已排。因此 $p_4(40)=78$。这是两个完整门槛（第一次节省1次、2次分别在20、40），目前不把 $p_4(k)=\lceil39k/20\rceil$ 附会成对所有高重数的定理。

[另一行生成器](../programs/10-general-tools-03.md#item-c11ac5c70712) 不枚举四变量单项式行。它把整个级数沿 $y=zv$ 限制到单变量，用所有指定生成函数的系数行在另一素数下检验。若输出满列秩，抽样值只是寻找整数非零子式的方式，使命题确定无误；输出不满秩时不能据此作否定。第三次实测使用650个四元取值、不同素数65521，6500行的秩恰为2157。[日志](../evidence/verification_logs-02.jsonl#L186)。
