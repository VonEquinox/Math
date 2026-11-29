# 五道数学题：第一份研究检查点

2026-11-28，UTC+08。五个 GPT‑6.2 Sol Ultra 子 agent 分别推进五条线。以下是早期取得的严格结果和未完成部分，不是五题全结案，也不主张历史首创。

| 方向 | 已得到 | 仍未得到 |
| --- | --- | --- |
| 截半二十面体 | 12 项解析构造；257 个预算内根反射折叠状态中，254 个严格排除 | 原多面体究竟 11 还是 12；一般分解不必落入折叠族 |
| 变形评价码 | 任意实组合立方体、所有次数的完整广义 Hamming 重量不随变形变化；任意单纯形乘积还解决了次数 1 和倒数第二层 | 任意非二元乘积的全部中间次数 |
| 低维乘积可加性 | 任意五边形平方为 10；一侧为组合单纯形乘积时，对任意另一因子可加；五边形乘扩展复杂度至多 6 的多边形也可加 | 任意凸多边形之间的加性；两个复杂度为 6 的六边形之积目前严格限在 11 或 12 |
| 圆周接触 | \(19\le T(3)\le22,\ 40\le T(4)\le62\)，所以提出的 24 与 64 不成立；圆盘内版本分别为 \(18\le T_{\mathrm{disk}}(3)\le21,\ 38\le T_{\mathrm{disk}}(4)\le61\) | 两个新上界是否锐；一般 \(T(k)\) |
| 四条单位根弦线 | 圆内共点的最短包围弧精确为 \(11/30\) 周；圆外且极轴为有理角时也精确为 \(11/30\) | 任意圆外共点的精确下界；更短反例已归约到有限圆分域 |

下一步：截半二十面体的折叠**子问题**只剩两个残量；即使它们都关掉，也还要处理非折叠的任意 11 项分解。评价码与圆周极值两条线则已经有自足的普适结果。

## 复跑方式

- 截半二十面体：把附录 7 个相应的 Python 文件放同一目录。依次运行 `python3 -B construct_ico.py` 和 `python3 -B replay_scope.py`。不要关闭 assert。
- 三角形乘积：编译 `triangle_slice_audit.cpp`（C++17），并运行 `python3 verify_triangle_wedge.py`（同目录需 `verify_circle_doubling.py`）。
- 圆内四弦：编译 `interior_arc.cpp`（C++17），将输出保存为 `interior_arc_candidates.txt`，再运行同目录 `verify_interior_arc.py`（依赖 SymPy）。输出 65 个模筛候选、45 个圆分域真候选，最小表项 \(11/30\)。

## 方向一：Icosidodecahedron: exact signed-coordinate decomposition and a restricted H3 folding audit

**Scope.** The exact linear extension complexity has not been decided here. [Engel–Kalinowski–Schymura](https://arxiv.org/html/2610.11950v1#S5.SS7), Table 5, report ordinary rectangle covering number 11 and the gap \(11\le\operatorname{xc}(P)\le12\); they could not resolve the refined covering bound. [Baeckelant–Vandaele–Gillis](https://arxiv.org/html/2605.14058v2#A1.SS3) give exact width-12 factors. The following provides a shorter analytic derivation of width 12 and makes its limitations precise.

### 1. Coordinate-sign folding gives an exact twelve-term decomposition

Let \(\phi=(1+\sqrt5)/2\). In one standard scale and orientation the vertices are
- \(2\phi e_i,-2\phi e_i\) for \(i=1,2,3\);
- the three cyclic permutations of \((\pm1,\pm\phi,\pm\phi^2)\), with independent signs.

One may equivalently identify the scaled vertex set as the 30 roots of \(H_3\) and take its convex hull. The set is invariant under every coordinate sign change. Normalize each facet inequality to \(n\cdot v\le1\), so its slack is \(S(n,v)=1-n\cdot v\). For scalar \(z\), put \(z_+=\max(z,0)\), \(z_-=\max(-z,0)\). Directly:

$$
S(n,v)=1-|n|\cdot|v|
+2\sum_{\ell=1}^3\bigl(n_{\ell,+}v_{\ell,-}+n_{\ell,-}v_{\ell,+}\bigr).
$$

The six correction terms are rank one and nonnegative. The residual is nonnegative: since vertex sign changes preserve the set, \( |n|\) is also an outer inequality normal with constant 1, and \( |v|\) belongs to the vertex set. The residual depends only on \(|v|\), and there are exactly six such vectors (three positive axis vertices and the three positive cyclic permutations); a separate column indicator factors each, so \(\operatorname{rank}_+(S)\le12\).

A rational-field verifier constructs all supporting planes by all \(\binom{30}{3}\) triples of vertices, exactly finds 20 triangular and 12 pentagonal faces, and checks all 960 original entries against the twelve explicit outer terms. All computations are in \(\mathbb Q(\phi)\) with exact signs.

### 2. The six-column residual really needs six terms

Use the six columns in order \(X,Y,Z,A,B,C\), where \(X,Y,Z\) are the three positive axes and \(A=(1,\phi,\phi^2), B=(\phi,\phi^2,1), C=(\phi^2,1,\phi)\). Set \(\alpha=2-\phi>0\), \(\beta=\phi-1>0\). Seven normal types remain after absolute values. For example the first two of the following rows correspond to normals \((\beta/2,\alpha/2,0)\) and \((\beta/2,0,\phi-3/2)\), respectively; their cyclic analogues and \((\alpha/2,\alpha/2,\alpha/2)\) yield the other rows. The matrix is

$$
\begin{pmatrix}
0&\alpha&1&\alpha&0&0\\
0&1&\beta&\alpha&\alpha&0\\
1&0&\alpha&0&0&\alpha\\
\beta&0&1&\alpha&0&\alpha\\
1&\beta&0&0&\alpha&\alpha\\
\alpha&1&0&0&\alpha&0\\
\alpha&\alpha&\alpha&0&0&0
\end{pmatrix}.
$$

One obtains a six-cell fooling set by using, in row order, columns \(Y,B,Z,A,C,X\) respectively in rows 1 through 6. Each indicated cell is positive. Looking at any two of them, at least one cross entry is zero; thus a single positive support rectangle covers no more than one indicated cell. The residual has ordinary and refined rectangle covering numbers, and nonnegative rank, all equal to 6. In particular, leaving the six coordinate correction terms unchanged and modifying **only** the residual cannot save one term. This does not imply that width 11 is impossible by other factorizations or by reoptimizing the correction terms.

### 3. More general root folding

Let \(r\) be one of the 15 root directions, and write \(F_r(x)=x\) if \(r\cdot x\ge0\), and otherwise \(F_r(x)=x-2r(r\cdot x)/\|r\|^2\). Reflection preserves the vertex set and the normalized facet-normal set. For any two selected sets of normals and vertices, the same proof gives

$$
1-n\cdot v=(1-F_r(n)\cdot F_r(v))
+\frac{2}{\|r\|^{2}}
\left((n\cdot r)_+(v\cdot r)_-+(n\cdot r)_-(v\cdot r)_+\right).
$$

Each of the last two outer products costs one if nonzero and zero if identically zero. Equal folded rows or columns are identified but can be replicated when lifting a factorization back. Therefore a post-fold state is exactly a pair of index sets from the 32 normals and 30 vertices. Search these finite states by shortest accumulated correction cost. Directions of either sign are equivalent under reflection in that plane; the action of the full 120-element group gives canonical states and preserves both further possible moves and residual nonnegative rank. No assumption of commutativity is made. An apparent zero-cost move is searched if it changes the state.

The actual exact enumeration under cost at most 11 has the following state counts. “Closed” means these particular residuals cannot finish using \(11-d\) or fewer further rank-one terms.

| Correction cost \(d\) | Canonical states | Closed by |
|---:|---:|---|
| 0 | 1 | Original problem, not claimed |
| 2 | 1 | None; \(20\times17\) remains |
| 4 | 4 | Refined cover for \(12\times10\), \(14\times11\); third state contains a group image of the \(14\times11\) case as submatrix. The \(15\times12\) case remains. |
| 5 | 2 | Refined covering, both |
| 6 | 16 | Refined covering, all |
| 7 | 14 | Refined covering, all |
| 8 | 55 | Ordinary rank, all |
| 9 | 47 | Ordinary rank, all |
| 10 | 69 | Ordinary rank, all |
| 11 | 48 | Ordinary rank, all |

The group-arithmetic verifier constructs reflection permutations directly, verifies all images exist in the respective sets and verifies closure gives 120 elements. The state count is conditional only on using these root reflections and representing their correction as the displayed nonzero terms. It does not assert any general \(11\)-term factorization must come from a fold.

A small refined-cover check is an integer multicover on maximal rectangles supported on positive entries. Each positive cell demands one selected rectangle. For any two cells with positive strict \(2\times2\) cross-product difference, the union of rectangles meeting either cell demands two. Extending to maximal rectangles cannot weaken coverage. Each recursive branch selects one rectangle touching an unsatisfied constraint; repetitions are allowed for indexed rectangles. The remaining deficits decrease by one precisely where the chosen rectangle touches. A family of constraints with disjoint rectangle choices provides a rigorous lower bound given by its total deficit. The accelerated verifier also removes a branch whose touched constraints are a subset of those touched by a different candidate in the branch. Such replacement is safe because repetitions are allowed. A timeout is unknown, not exclusion.

Numerical low-rank trials on some small residuals were not used for any lower bound.


### Reproduction and checkpoint

From this directory, with Python assertions enabled:

~~~
python3 construct_ico.py
python3 replay_scope.py
~~~

The full replay finished. It checked 257 canonical states and strictly
closed 254 with cost budget 11. The two nontrivial folded state masks that
remain are `(d,facet_mask,vertex_mask)=(2,393967375,72931325)` and
`(4,121308943,68703189)`. The unfolded problem is a third remaining state.
Representative bitmasks are tied to the ordering from `construct_ico.py`.
Audit output `replay_scope.log` records completed checks; the optional
`residual_rrcb_long.log` and `smt_scout.log` are progress, not certificates
for any unclosed state. If the latter solver returns UNSAT it still needs an
independent proof or exact replay for a certificate claim.

## 方向二：单纯形乘积顶点评价码：两档精确层及变形反例

令 \(P\) 为任意组合等价于 \(\prod_{i=1}^{m}\Delta_{n_i-1}\) 的实凸多胞体，\(n_i\ge2\)，\(d=\sum_i(n_i-1)\)，\(N=\prod_i n_i\)。按原面格把其顶点标为 \(v\in\mathcal V=\prod_i\{0,\ldots,n_i-1\}\)，不要求坐标是笛卡尔乘积。定义 \(C_e(P)=\{(f(v))_v:\deg f\le e\}\)。第 \(j\) 广义 Hamming 权 \(d_j(C)\) 是 \(j\) 维子码所有向量的支撑并集的最小大小。以下证明两个可完全处理的次数，并明确拓展到所有次数会在哪里失败。

### 1. 一次码：所有权由面数预算决定

给定非负整数 \(h\)，记
$$
M_h(n)=\max\left\{\prod_i b_i:1\le b_i\le n_i,\ \sum_i(b_i-1)\le h\right\}.
$$
任意 \(P\) 的仿射维数 \(\le h\) 的顶点子集最多有 \(M_h(n)\) 个顶点，且 \(P\) 有一个实际面达到它。

**证明。** 对 \(h\) 归纳；\(h=0\) 显然。对非空顶点子集 \(S\)，将 \(P\) 换成其最小包含面，令 \(q_i\) 是 \(S\) 在第 \(i\) 因子所使用的标签数。若 \(S\) 不为单点，固定一个 \(q_i\ge2\)。对每个使用的标签 \(a\)，设 \(S_a=\{v\in S:v_i=a\}\)。排除标签 \(a\) 的真小面在最小包含面中是一个面；其支撑函数在 \(S_a\) 严格正，在 \(S\setminus S_a\) 为零，因此后者仿射维数 \(\le h-1\)。对应真面只把 \(q_i\) 减一。归纳得
$$
(q_i-1)|S|=\sum_a |S\setminus S_a|\le q_i M_{h-1}(q-\mathbf e_i).
$$
从 \(M_{h-1}(q-\mathbf e_i)\) 的一个最优选择出发，把 \(b_i\) 增一，乘积至少放大 \(q_i/(q_i-1)\)，而维数预算只多用一。因此右侧除以 \(q_i-1\) 不超过 \(M_h(q)\le M_h(n)\)。达到上界的 \(b_i\) 直接定义实际乘积面，其维数 \(\sum_i(b_i-1)\)。证毕。

因为非空 \(S\) 上一次评价的秩恰为 \(1+\operatorname{affdim}(S)\)，故
$$
d_j(C_1(P))=N-M_{d-j}(n)\quad(1\le j\le d),\qquad d_{d+1}=N.
$$
计算时将维数分给当前 \(b_i\) 最小且尚未达到上限的因子即可：对已选的一单位增长，其对数收益 \(\log((b_i+1)/b_i)\) 随 \(b_i\) 递减。例：任意组合 \(\Delta_2\times\Delta_2\) 的一次码长度 9、维数 5，权层为 \(3,5,7,8,9\)，不要求标准直积几何。

### 2. 次最高阶：整个码都是对角等价的

为每个因子及标签 \(a\) 选非负的真面仿射松弛 \(\ell_{i,a}\)，在顶点 \(v\) 上恰当 \(v_i=a\) 为正。令 \(D_v>0\) 是顶点 \(v\) 处所有 \(d\) 个活跃面的梯度行列式的绝对值，定义
$$
w_v=\bigl(D_v\prod_i\ell_{i,v_i}(v)\bigr)^{-1}.
$$
**结论。** 坐标乘以正数 \(w_v\) 后，\(C_{m-1}(P)\) 恰变为标准仿射笛卡尔单纯形乘积的同次码 \(C_{m-1}^{\mathrm{cart}}\)。特别是所有广义权、所有支撑和所有在固定支撑上的缩短维数只取决于 \(n_i\)。

**第 1 步：在每个二元盒上得到公共权。** 任选每个因子的两个字母，所得 \(2^m\) 点是 \(P\) 的一个真实 \(m\) 维立方体面。它在自身仿射空间上是 \(m\) 个二次式 \(F_i=\ell_{i,a_i}\ell_{i,b_i}\) 的全交：任意选择每对中的一个零超平面都是立方体一个真实顶点，活跃梯度满秩，所以没有额外解或无穷远解，且各点约化。可用 Euler–Jacobi 留数式
$$
\sum_v\frac{f(v)}{\det\nabla(F_1,\ldots,F_m)(v)}=0\qquad(\deg f\le m-1).
$$
下面仅用 Cayley–Bacharach 给出本情形的带权版本。固定面上的仿射坐标和按因子排序的行列式，设 \(a_v\) 为立方体 \(m\) 个零松弛梯度的有符号行列式，\(L_v\) 为在 \(v\) 为正的每组唯一松弛之积。对沿因子 \(i\) 相邻的 \(v,v'\)，其余组相同；按第 \(i\) 行展开行列式可见 \(a_vL_v-a_{v'}L_{v'}\) 的顶次部分中，第 \(i\) 个不同因子形成的线性组合落在其余各组公共活跃梯度的线性生成空间内。乘上其余组的正松弛顶次项后，每项含一个完整 \(F_j\) 的顶次项。因而可减去对应仿射 \(F_j\) 的多项式倍数，把次数降至 \(m-1\)，同时不改顶点值。由边图连通，所有 \(a_vL_v\) 在评价空间 \(C_m/C_{m-1}\) 中有同一类。该类非零，因为 \(L_v\) 只在 \(v\) 非零，[完全交的 Cayley–Bacharach 定理](https://arxiv.org/abs/math/0311129) 禁止次数 \(\le m-1\) 只在一个顶点非零。因 \(L_v/L_v(v)\) 是坐标指示，将任意评价向量按这些指示展开，得到恰好上述权 \(1/(a_vL_v(v))\) 的关系。

沿盒子边翻一个字母，\(a_v\) 只替换一行，其他梯度在边方向为零，而被替换的活跃行在边方向的导数符号相反，故符号交替。另一方面，原多胞体在盒子中被共同固定的 \(d-m\) 张真面具有独立梯度；选切空间基并补齐这些公共梯度，得到 \(|a_v|/D_v\) 与盒子中选哪个 \(v\) 无关。又 \(L_v(v)=\prod_i\ell_{i,v_i}(v)\)。于是给盒子整体常数及符号后，在乘权数据 \(g(v)=w_v f(v)\) 上得到标准交替和为零。

**第 2 步：盒子等式恰好刻画整个码。** 选默认字母 0。仅用每个因子选择 \(\{0,a_i\}\)、所有 \(a_i\ne0\) 的盒子已有 \(\prod_i(n_i-1)\) 个独立等式，因为每个方程包含独有的全非零角点。另一方面，对每个至多指定 \(m-1\) 个非零字母的部分标签 \(A\)，取对应松弛的乘积 \(f_A\)。把它们评价在只指定这些字母、其余字母均为 0 的角点 \(v_A\) 上，得对角非零的三角矩阵，所以有 \(N-\prod_i(n_i-1)\) 个独立向量。标准直积同次数的码显然满足盒子交替规则：每个总次数 \(\le m-1\) 单项式漏掉至少一组变量；同一三角构造给其同样的下界。故两个码在乘权后等于同一个盒子零空间，证毕。

更一般地，任意 \(0\le e<m\)，真实 \((e+1)\) 维二元立方体面的上述带权约束给出 \(C_e(P)\) 的完整检查矩阵：对每个拥有 \(>e\) 个非零字母的标签 \(v\)，取 \(e+1\) 个非零组为可变组，分别在 0 和 \(v_i\) 之间变动，其余标签都固定为 \(v_i\)。该盒子方程的最高非零字母数角点唯一，就是 \(v\)，故相互独立；至多 \(e\) 个字母的松弛乘积给反向维数下界。不过此时固定因子的正松弛值不能从权中忽略，一般不能全部同步成同一套无权盒子约束。

#### 次最高阶的最小权支撑

设 \(n_\ast=\min_i n_i\)。一个非零支撑 \(S\) 必须与每个含 \(v\in S\) 的二元盒再相交至少一次。逐组均匀选另一个字母来生成盒子，则另一点 \(u\in S\) 出现在该盒子的概率为 \(\prod_{i:u_i\ne v_i}(n_i-1)^{-1}\le (n_\ast-1)^{-1}\)。并集界给 \(|S|\ge n_\ast\)，在一条最小因子的真实坐标线上取其他组的松弛乘积可取等。

- 若 \(n_\ast>2\)，取等要求每对支撑点只差同一个最小大小的因子的一个标签。两两 Hamming 距离一迫使全支撑位于一条坐标线上，大小又迫使它完整。乘权后的码字在这条线上为常数。
- 若 \(n_\ast=2\)，最小支撑恰为一对只在二元因子上不同的顶点。若它们的 Hamming 距离是 \(h\)，乘权后的相对符号为 \((-1)^{h+1}\)，从所有盒子规则可直接验证其充分性。

#### 次最高阶的全部权：有限组合极值

将部分标签 \(A\) 看作每组至多选一个非零字母的集合，写 \(A\preceq v\) 表示 \(v\) 扩展它。设 \(\uparrow\mathcal F=\{v:\exists A\in\mathcal F,\ A\preceq v\}\)。标准直积对任意次数 \(e\) 有
$$
d_j(C_e^{\mathrm{cart}})=
\min\{|\uparrow\mathcal F|:|\mathcal F|=j,\ |A|\le e\text{ 对每个 }A\in\mathcal F\}.
$$
证明是 footprint：用每组的非零字母指示作为仿射坐标，顶点理想由 \(x_{i,a}^2-x_{i,a}\) 和 \(x_{i,a}x_{i,b}\ (a\ne b)\) 生成，标准单项式恰为上述部分标签。对独立码字作前项消元，\(j\) 个不同标准前项及其所有标准倍数都进入新理想的前项理想；支撑大小即原点数减共同零点数，不小于其上影。反过来直接取选定指示单项式达成。该机制与 [Beelen–Datta 的仿射 Cartesian 码 footprint](https://arxiv.org/abs/1706.02114) 类似；那里的每组参数是单坐标链，而这里是多坐标单纯形的星形部分标签。结合对角等价，上式亦给任意组合实现的 \(e=m-1\) 的全部权，不主张任意中间次数已经解决。

### 3. 每个次数的最小支撑：何时只能是坐标面

设 \(L=\#\{i:n_i\ge3\}\)，且 \(0\le e<m\)。不妨将字母数排序为 \(n_1\le\cdots\le n_m\)。以下结论由第 2 节的局部带权关系推出：

- 最小重量为 \(D=\prod_{i=1}^{m-e} n_i\)；任取 \(e\) 个最大字母数组并固定一个标签，其余因子自由，即由 \(e\) 个松弛的乘积达到。
- 若 \(e\le L\)，这些坐标面恰是全部最小支撑；存在并列时可任选满足同一乘积下界的组。每个最小词都与该松弛乘积的评价成比例。
- 若 \(e>L\)，最小支撑必须固定每个非二元组。剩余支撑在二元字母标号上是一个 \(\mathbb F_2\)-仿射平坦，维数 \(m-e\)。这是必要的组合条件；并不保证每个这类平坦对某个给定几何实现都由实多项式实现。

**证明。** 称 \(S\) 为 \(e\)-停止集，若每个真实的 \((e+1)\) 维二元盒（其余组标签固定）与 \(S\) 不恰交一点。任何 \(C_e\) 的支撑都是停止集，因为每个盒子关系的系数全非零。非空停止集容量和取等结构可对组数归纳。\(e=0\) 时每条边要求两个端点同进同出，边图连通，故 \(S=\mathcal V\)；\(e=m\) 时无约束，最小集合是单点。

按组 \(i\) 切片。若存在空切片，把任一非空切片与空切片配对，可知它内部是 \((e-1)\)-停止集。因此每个非空切片至少含剩余组中最小 \(m-e\) 个字母数的乘积，后者 \(\ge D\)。取等必恰有一个非空切片。若全切片非空，则每片是 \(e\)-停止集，大小至少为剩余组中最小 \(m-e-1\) 个字母数的乘积（空积为 1）；再乘 \(n_i\) 仍 \(\ge D\)。取等强制所有切片均达该下界。这也证明了所有停止集的下界。

若 \(e\le L\)，取等时二元组不允许有空切片，因为去掉一个二元组后会将至少一个多于二元的组纳入最小 \(m-e\) 个，严格增加下界。取等的全非空切片情形中，若 \(i\) 为非二元组，则 \(e<L\)（否则 \(n_i\) 会把一个二元组挤出，严格增加下界）；故剩余组有足够非二元组，归纳给出所有切片都是固定 \(e\) 个非二元组的坐标面。两片的坐标面 \(U,V\) 若不同，因大小相同可取 \(u\in U\setminus V\)。在 \(U\) 的 \(e\) 个固定组中，每组在 \(u\) 的标签与任一备选之间变化，余组固定到 \(u\)，得到恰与 \(U\) 相交一次的 \(e\)-盒。\(u\) 违反 \(V\) 的某个固定坐标：若该组变化，因至少三种字母，可选一个不等于 \(V\) 固定值的备选；若该组不变，则已排除 \(V\)。于是这个盒与 \(V\) 不交，配合两片即产生一个禁用的 \((e+1)\)-盒。故所有切片相同，整体仍为所述坐标面。单一非空片的取等情形由 \(e-1\) 的归纳结论处理。

若 \(e>L\)，最小集合取等时每个非二元组选全切片会严格增加乘积（最小 \(m-e\) 项均为二元），所以每个这样的组恰有一片活跃。剩下的纯二元问题中，全活跃两片均为维数 \(m-e-1\) 的二元仿射平坦（归纳），记为 \(U,V\)。给定一组使 \(U\) 投影双射的 \(m-e-1\) 个坐标，将这些坐标固定到任意可能值，余坐标给出相应的 \(e\)-盒。它与 \(U\) 恰交一点，故必须与 \(V\) 有交才不违反停止条件。于是同一坐标投影对 \(V\) 也双射，反向亦然。两片方向因此拥有同样的坐标基；在 \(\mathbb F_2\) 上这确定方向：把一个公共坐标基化为单位矩阵，另一个列的第 \(j\) 个系数恰决定能否替换第 \(j\) 个基列。故两片方向平行，其并是一个仿射平坦。若仅一片活跃，则用 \(e-1\) 归纳即可。反过来，维数 \(m-e\) 的二元仿射平坦与维数 \(e+1\) 的坐标盒若相交，交维数至少一，所以这些平坦恰是纯二元问题的最小停止集。实码字仍必须满足带权关系，从而可能只实现其中一部分。任意最小支撑上的码空间只有一维，否则可线性消去一个坐标而不使整个字为零，与最小性矛盾。

### 4. 所有组合立方体：全次数、全部权

设所有 \(n_i=2\)，故 \(d=m\)。对一个部分标签 \(A\) 只记录已选非零位置，可视作 \([m]\) 的子集，\(\uparrow\mathcal F\) 为布尔偏序上的上影。则 **任意组合 \(m\)-立方体的所有次数都满足**
$$
d_j(C_e(P))=\min\{|\uparrow\mathcal F|:\mathcal F\subseteq\{A\subseteq[m]:|A|\le e\},\ |\mathcal F|=j\}.
$$
次数 \(e=0\) 和 \(e\ge m\) 分别是常数码和满空间，直接成立。其余次数的证明如下。

在齐次多项式环 \(S=\mathbb R[x_0,\ldots,x_m]\) 中，令 \(I\) 为仿射顶点齐次化后的消失理想。\(I\) 包含 \(m\) 个由相对面松弛相乘得到的分裂二次式。它们形成长度 \(m\) 的正则序列：逐对选取一个零超平面时，交为唯一相应顶点，且梯度独立，故齐次公共零点集维数为零（仿射锥高度 \(m\)）；多项式环 Cohen–Macaulay，达到了生成元数的高度，因此是正则序列。由第 2 节的检查矩阵与三角性，\(C_e(P)\) 的维数为 \(\sum_{h\le e}\binom{m}{h}\)。

给定一个 \(j\) 维子码，选其线性独立的次数 \(e\) 齐次代表，加入 \(I\) 得到 \(J\)。于是 \(\dim(S/J)_e=\dim C_e(P)-j\)。[Abedelfatah 的分裂 EGH，定理 3.4](https://arxiv.org/pdf/1309.2776) 给出同 Hilbert 函数且包含 \(x_1^2,\ldots,x_m^2\) 的单项式理想 \(L\)；此定理允许正则序列长度小于变量数。该平方理想外的次数 \(e\) 单项式恰为 \(x_A x_0^{e-|A|}\)，因此其中恰有 \(j\) 个进入 \(L\)，对应某个 \(\mathcal F\)。在足够大的次数 \(t\ge e+m\)，对所有 \(B\in\uparrow\mathcal F\) 有 \(x_B x_0^{t-|B|}\in L\)，故 \(\dim(S/J)_t=\dim(S/L)_t\le2^m-|\uparrow\mathcal F|\)。子码共同零点上的评价可从 \(S/J\) 因子化，且充分大次数在任何顶点子集上可达满秩，因此共同零点最多 \(2^m-|\uparrow\mathcal F|\)。这证明下界。反过来，选对应的松弛乘积 \(f_A\)，三角性保证独立，支撑并集恰为其上影，得上界。

不能把这一步直接套到非二元因子：相对面配对不再给出与真实点数匹配的分裂二次完全交，普通 EGH 的布尔上影也不会维护每组只许选择一个非零字母的额外限制。

### 5. 变形反例：不能外推出全次数的码等价

标准三维立方体变为
$$
0\le y,z\le1,\qquad 0\le x\le1+\varepsilon z
$$
后，原来被 \(x-y=0\) 选出的四个对角顶点变为 \((0,0,0),(1,1,0),(0,0,1),(1+\varepsilon,1,1)\)。其仿射行列式绝对值是 \(\varepsilon\)，所以不再共面；原来四点上的零支撑不再可实现，尽管一次码的广义权数值仍相同。取 \(\varepsilon=1/20\) 时，所有原来非零的四阶评价子式仍非零：这些行列式关于 \(\varepsilon\) 仿射线性，初值为绝对值至少一的整数，斜率由四行范数均至多二的 \(0,1\) 矩阵的 Hadamard 界至多 16。因而变动小于一。这样不会新增依赖而确实损失了原依赖，评价拟阵不同，任意坐标置换也不能挽救。

对任何 \(m\ge3\)、\(1\le e\le m-2\)，可乘上 \(e-1\) 个标准二元因子并把其支撑固定在全零标签。真直积中用它们的零字母指示之积，乘以 \(x-y\)，得到总次数 \(e\) 的相应支撑。变形中因附加因子是真直积，按这些二元变量唯一化为多重线性表达；支持只在全零标签迫使此表达含这些零字母指示的整乘积。因此首三组的剩余评价必来自次数 \(\le1\)；这也可逐组作有限差分，\(e-1\) 次差分后首三组次数至多 \(1\)。不可能达到消失模式。再附加任意标准二元因子，只需在其每个切片上限制，结论仍有效。可取充分小的正有理 \(\varepsilon\)，使全部原来非零的评价子式保持非零；因至少一个子集秩严格增加，这也给出相应的拟阵变形，而不否定全次数立方体 GHW 的数值不变性。

## 方向三：乘积扩展复杂度：组合单纯形乘积与五边形的加性

Minhao Liu 的[预印本 v1（2026-11-25）](https://arxiv.org/abs/2611.33631)对一般多面体给出严格次可加的例子：某个 24 维有理多面体 $P$ 满足 $\mathrm{xc}(P)=40,\ \mathrm{xc}(P\times P)=79$，并问严格次可加的平方能有多低维。该反例经过从部分松弛矩阵到多面体的楔入，不能看成两个多边形的反例。这里证明两条精确的低维/结构结果，暂不声称文献首创。

1. 若 $Q$ 仅在面格意义下等价于非平凡单纯形的笛卡儿乘积，则对任意多面体 $P$，$\mathrm{xc}(P\times Q)=\mathrm{xc}(P)+\mathrm{xc}(Q)$。包括所有凸四边形和所有组合立方体，其实现不必是仿射笛卡儿乘积。
2. 对任意凸五边形 $Z$，若 $P$ 是扩展复杂度至多 5 的任意多面体，或者扩展复杂度为 6 的任意凸多边形，则 $\mathrm{xc}(P\times Z)=\mathrm{xc}(P)+5$。因此任意两个五边形的乘积需要精确 10 面，且五边形乘任意六、七边形都不存在节省。此证明也给出五边形乘更复杂多边形发生节省所必需的支撑模板。

以下使用 [Tiwary–Weltge–Zenklusen](https://arxiv.org/abs/1702.01959) 的金字塔加性（包括线段），以及 Yannakakis 松弛矩阵定理。单纯形公式已知，它与组合乘积的任意实现要区别开。

### 1. one-hot 层消元

设 $A=(A_i)$ 是非负列矩阵，每个非零行至少含一个零。把列索引扩充为 $(i,t_1,\ldots,t_k)$，其中每个 $t_j$ 遍历 $[s_j]$，$s_j\ge2$。每列由顶端 $A_i$ 和 $k$ 个行组组成。第 $j$ 组只有第 $t_j$ 个坐标严格正；其数值允许依赖全部列索引。则新矩阵的非负秩等于 $r_+(A)+\sum_j s_j$。

上界直接以 $A$ 的基向量补上各组的标量单位方向。下界归纳：最后一组有 $s$ 行，记 $L=r_+(A)+\sum_{j<k}s_j$。在某个 $r$ 项分解中，丢掉未用项；令 $G_t$ 为最后一组第 $t$ 行为正的生成元集合。这些集合非空、两两不交，因为每个被使用的生成元只能附在有其全部正位的目标列。在固定 $t$ 的列层中，删掉最后一组可得到同一类的 $k-1$ 组问题，因此
$$
r-\sum_{u\ne t}|G_u|\ge L.
$$
若 $r\le L+s-1$，选 $t\ne u$ 可见每个 $|G_u|=1$。$G_t$ 的唯一项必须用于该层的每一列。除此组第 $t$ 行外，其他每行均在某个该层列上为零，故该生成元只在这一行非零。删掉这 $s$ 项，余下在固定 $t$ 层仍需生成同一个 $k-1$ 组矩阵，但只有至多 $L-1$ 项，矛盾。

组合单纯形乘积的面格允许把松弛矩阵精确排成这样的 one-hot 层。实际 slack 值无须等于 1，亦无须沿某因素保持不变。单独应用得 $Q$ 的扩展复杂度等于面数，和 $P$ 的松弛矩阵做 1-product 再应用即可。更一般地，$A$ 为部分松弛矩阵也适用。

### 2. 五边形：发生节省时五条边的生成元都被迫分裂

设 $p=\mathrm{xc}(P)$，$Z$ 是五边形。五边形有 $r_+=5$，例如用下述两标记每行覆盖界。在乘积 slack matrix 中，“顶端”指 $P$ 的行，“底端”指 $Z$ 的五行，列索引有序对 $(x,y)$。假设有 $r\le p+4$ 项的非负分解，均使用。只在底端非零的项称纯底项，同时在两侧非零者称混合项。记 $G_f$ 为 Z 第 $f$ 条边的 slack 行为正的项。

1. **每条底边最多两项。** 当 $y$ 在边 $f$ 的两个端点上，$G_f$ 中的项全部消失；这些列是面 $P\times f$ 的松弛矩阵，省去零行与冗余行不改变秩。由线段加性它需要 $p+2$ 项。因此 $|G_f|\le r-(p+2)\le2$。
2. **若某条边有混合项，其另一标签只在该底边非零。** 选择该混合项某个正顶行上的零 slack 顶点 $x$，便在这个 $x$ 的整个层禁用它。这一底边有三个正 slack 顶点，故须存在第二项；它在这三列都要为正，而其他每行至少在这三列中的一列为零。故第二项的底支撑恰为 $\{f\}$。若两项均混合，对称地它们都是底单行项。
3. **记 $B$ 为仅有混合项的底边集合，$t=|B|$。** 其余每条有混合的边由一个独有纯底单行项服务。完全没有混合的边则只使用其他纯底项；若有 $k$ 条这样的边，至少需要 $k$ 项。证明后一断言：把五边形循环顶点编号，使行 $f$ 在顶点 $f,f+1$ 为零；标记 $f+2,f+4$ 两个正格。任一支撑矩形至多覆盖两个标记：一列显然；若有三列则至多一行；若两列两行，则两行必相邻且各只有一个标记落在共同正的两列。因而任意保留 $k$ 行的子表需要至少 $k$ 个矩形。固定任意 $x$ 即可应用。于是纯底项数至少 $5-t$。
4. **若 $t\le4$，必矛盾。** 对 $t=0$，五个纯底生成元不能服务任意顶层 slack；其余至多 $p-1$ 项。对 $1\le t\le4$，有一对相邻底边包含至少 $\lceil t/2\rceil$ 条 $B$ 中的边（对 $t=3,4$，因为五环最大独立集为 2；$t=1,2$ 显然）。取两边的共同顶点，只看此 $y$ 的顶块。除纯底外，又禁掉这 $\lceil t/2\rceil$ 条底边上的 $2\lceil t/2\rceil$ 个互异混合项。不能服务顶块的项数至少 $(5-t)+2\lceil t/2\rceil\ge5$，矛盾。

综上，只可能 $t=5$：五条边各有两个底支撑为单行的混合项，合计十个互不相同的混合项。若 $p\le5$，则 $r\le9$，不可能。此结果本身不禁止 $p\ge7$。

### 3. 当 $P$ 为多边形且 $p=6$ 时，排除余下模板

现在 $r\le10$，所以除了上述十个混合项没有别的项。给每个混合项标记其底行 $f$。记 $n$ 为 $P$ 边数，故 $n\ge6$。我们证明顶边行 $a$ 需要一些额外顶支持限制。

- **每条顶边至多三个混合项。** 在顶边 $a$ 的两个端点固定 $x$，留下线段 $\times Z$，需要 $2+5=7$ 项。所以顶行 $a$ 的正项数至多 $r-7=3$。每个底标签在这些项中最多一次；若同一底行的两个项均在顶行 $a$ 正，在 $a$ 上的 $x$ 会同时禁掉它们，无法得到任何正的该底行 slack。
- **至少一个项的顶支撑恰为单行 $\{a\}$。** 对 $P$ 中任意不在 $a$ 上的顶点 $x$，称顶行 $a$ 中不被 $x$ 的零位置禁掉的项为可用。它们的底标签必须包含两条不相邻的底边：否则所有可用底边至多是相邻两条，取两边共顶点 $y$ 即令顶端正格 $S_{a,x}$ 无项支付。在至多三个标签上构造“不相邻”边图，这个图是五环补图的一个诱导子图，至多三点、无三角，且至少一条边。因此有一个公共标签出现在每条不相邻对中。其项在每个 $a$ 外的 $x$ 都必须可用；若该项的顶支撑还含一条不同边 $b$，则某个 $b$ 上而不在 $a$ 上的顶点会禁掉它，矛盾。所以顶支撑只有 $\{a\}$。
- **若恰一个顶单行项，另外两个必为共享项，底标签彼此相邻。** 若只存在一个不相邻对，那一对的两个标签都具有上段的必用性质，从而应有两个顶单行项。故恰一个顶单行时，不相邻图是长 2 的路径，其两个非中心点在原五环相邻。二项必须都是顶共享项，否则顶单行不止一个。
- **两个不同顶行不能对应同一共享项对。** 若行 $a,b$ 的两个共享项相同，它们都支持 $b$。取 $x$ 在 $b$ 上、不在 $a$ 上，会同时禁掉两项，剩余的一个标签不足以支付顶行 $a$ 的全部相应列，矛盾。

设有 $s$ 个顶共享项（顶支撑大小至少二），$c$ 个顶行恰有一个顶单行项。其余 $n-c$ 行至少有两个顶单行项，所以
$$
c\ge 2n-10+s,\qquad c\le n,\qquad c\le \binom{s}{2}.
$$
若 $n\ge7$，则 $s\le10-n\le3$，但 $c\ge4+s$，不可能。若 $n=6$，仅 $s=4,c=6$ 可能满足三式；此时四个共享项的全部六对都出现，其对应底标签必须两两相邻。这在五环中不可能。证毕。

### 边界和来源

- 没有得到任意两个多边形的加性，也没有给出新的最低维一般反例。得到的必要条件包括：若某个平面多边形的**平方**有严格节省，它至少六边；若一个平面反例的一侧是五边形，另一侧的扩展复杂度必须至少七。
- 普通六边形的扩展复杂度可为 5 或 6；每个七边形都是 6，见 [Padrol–Pfeifle](https://doi.org/10.37236/4315)。因此五边形乘任何六、七边形都覆盖。八边形这里只声明扩展复杂度为 6 者（含正八边形），不假设所有八边形都取 6。
- 组合单纯形-乘积的条件可由面格识别，见 [Yu–Masuda 关于此组合类型的判据](https://arxiv.org/abs/1609.05761)。它不是用 Minkowski 和等别的运算替代笛卡儿积。

## 方向四：三角形乘积的圆周接触数：否定前两个猜测值，给出指数构造

令 \(T(k)\) 为任意组合等价于 \((\Delta_2)^k\) 的有界凸多面体，经过仿射平面投影后，在一个圆上的不同原顶点像的最大数。允许其余顶点像在圆外。令 \(T_{\rm disk}(k)\) 为附加整个像在该圆盘内的版本。下列证据并不求得 \(k=3,4\) 的精确值：

| \(k\) | 任意其它点位置 \(T(k)\) | 圆盘内 \(T_{\rm disk}(k)\) |
|---:|---|---|
| 1 | 3 | 3 |
| 2 | 8 | 8 |
| 3 | \(19\le T(3)\le22\) | \(18\le T_{\rm disk}(3)\le21\) |
| 4 | \(40\le T(4)\le62\) | \(38\le T_{\rm disk}(4)\le61\) |

因此基于正多边形面预算所猜出的 \(T(3)=24,T(4)=64\)，即便在允许圆外点的版本也都不成立。这不否定主非负秩猜想，它只限制了这一面格类别。圆周接触点也无须等角或都是完整投影的暴露顶点。

### 1. 符号版立方体约束

记 \(H\) 为不在圆上的原顶点字母。任取一个实际组合三维立方体面，根据它的三对相对面写 \(f_i=L_{i,0}L_{i,1}\)（面松弛为非负）。在面仿射空间中，三个二次式的公共零点恰好是八个顶点，都是约化的，也没有无穷远解。几何细节见 [变形乘积的 Cayley–Bacharach 说明](https://github.com/VonEquinox/Math/blob/main/research/regular-polygons/updates/FOUR_TRIANGLE_CIRCLE_ZH.md)。将投影圆方程 \(q\) 拉回，Euler–Jacobi 公式给出
\[
\sum_{v\text{ in the cube}}q(v)/J(v)=0,\qquad
J(v)=\det\big(\partial f_i/\partial x_j\big)(v).
\]
依据是 \(\deg q\le\sum\deg f_i-3-1=2\)；见 [Ivan Soprunov, Global residues for sparse polynomial systems](https://doi.org/10.1016/j.jpaa.2006.06.012)，以及 [Karasev, Residues and the Combinatorial Nullstellensatz](https://arxiv.org/abs/1503.08004)。

\(J(v)\) 的符号沿立方体棱交替：在任一顶点，梯度矩阵第 \(i\) 行是活动面梯度乘未活动面的严格正松弛。相邻两顶点有两行活动面梯度相同，唯一改变的梯度沿从第一点到第二点的棱方向的点积分别严格正、严格负；行序固定，故行列式变号。于是编号给出 \(J\) 的符号为（同一立方体内的）一个共同符号乘二部染色的奇偶性。

这提供三层必要条件：

1. 立方体最多不能恰有一个 \(H\) 中的点，正是普通 Cayley–Bacharach 条件。
2. 如果所有非圆点都在圆盘内，\(q\) 在 \(H\) 同号；每个非空立方体交集必须同时含奇偶两种颜色。
3. 若允许内外混合，则以 \(q(v)\) 的符号乘立方体的二部染色，任一立方体交集非空时也必须有正有负。**同一个 \(H\) 中的顶点在所有立方体里共享同一个原始内外符号。** 因而可以用严格有限的布尔检验排除支持集。

符号混合只是必要条件，满足它的掩码不是实际多面体实现。

### 2. 三三角：先由空片几何压到 22

每个固定一个字母的片是双三角面。若片没有 \(H\) 中的点，则九个原顶点都投到圆上，它最多贡献六个不同像（证明见上一份说明 §6，重复圆点使一条边塌缩，再沿两个四边形把另两条边也塌缩）。对某一固定坐标的三个片，令 \(z\) 为无 \(H\) 片数、\(h=|H|\)，不同圆像总数至多
\[
27-h-3z.
\]
取三个坐标中缺失片数最大的取得更强上界。

若 \(H\) 非空，最低 \(h=3\)（上一份说明的一般二次支撑定理）。当 \(h=3\) 时，固定其中一点 \(v\)，经过它的三维二字母盒有八个；另一个和它 Hamming 距离 \(d\) 的点能覆盖其中 \(2^{3-d}\) 个。剩余两点必须分别覆盖四个且不交，只能是在同一坐标改成另外两个字母。故 \(H\) 是一条三点轴线，使某个坐标有两个空片，最多贡献 \(27-3-6=18\)。

若 \(h=4\)，每点必须有 Hamming 距离 1 的 \(H\) 邻居，否则其他三点最多覆盖六个二字母盒。由距离 1 连边形成的图无孤立点：若连通，任一生成树若要在三坐标都看到三个字母，每个坐标至少需要两条改变该坐标的边，三边之树不够；若不连通，只可能为两对邻边，仍至少一个坐标在两对内部同时不变，最多见两个字母。故这时也有空片，从而不超过 20。\(h\ge5\) 时顶点数已给出 22 上界；全在圆上时用三个双三角片给 18 上界。这证明 \(T(3)\le22\)。

计算机核验发现 \(h=5\)、且无空片的 162 个候选没有一个满足同号条件，故圆盘版本不超过 21。之后的四三角界需要计数，也提供上述三三角筛选的独立复核。

### 3. 四三角：切片一致性进一步排掉 63

用字母集合 \(\{0,1,2\}^4\) 标顶点。每一坐标固定一字母得一个三三角片；每个坐标的三片分割全部 81 个顶点。

- 若总有至少 **63** 个不同圆像，每个三三角片至少贡献 \(63-2\cdot22=19\) 个，且全体 \(H\) 大小不超过 18。精确枚举三三角局部掩码，只有 \(h=5,6,7,8\) 可能贡献至少 19；对于每个坐标，三个片的大小排序后只能是 \(555,556,557,566,558,567,666\)。
- 若圆盘内有至少 **62** 个不同圆像，任一片至少贡献 \(62-2\cdot21=20\)，且全体 \(H\) 大小不超过 19。使用同号条件，各片至少六点，因此三个片大小只可能为 \(666,667\)。

对三三角局部掩码枚举全部 27 位子集，测试 \(27-h-3\max z\) 与 27 个立方体的必要条件。阈值取至少 19；局部计数为：

| \(h\) | 只约束非单点 | 要求同号可行 |
|---:|---:|---:|
| 5 | 162 | 0 |
| 6 | 1116 | 81 |
| 7 | 6372 | 594 |
| 8 | 33912 | 1944 |

四三角按第一坐标三片叠合。先固定第一片在 \((S_3)^3\rtimes S_3\) 字母及坐标对称下的一个轨道代表，再遍历其他两片；如果后二片同大小可仅取非降序。检查另三个坐标的九片是否也在局部集合中。这里轨道仅作为减枝；所有判断为整数位运算。

| 首三片大小 | 版本 | 叠合后九片全通过 | 再要求全图统一内外符号 |
|---|---|---:|---:|
| 555, 556, 557, 566, 567 | 任意 | 0 | 0 |
| 558 | 任意 | 1 | 0 |
| 666 | 任意 | 1 | 0 |
| 666, 667 | 圆盘内 | 0 | 0 |

最后一列用各立方体上的符号不能单色的约束进行完整二元递归，将对每个原顶点符号的决定在全部约束中共享；全体符号同时取反不变，可固定首位。没有以浮点优化失败替代排除。这给出 \(T(4)\le62,T_{\rm disk}(4)\le61\)。

复跑：

~~~sh
g++ -std=c++17 -O3 triangle_slice_audit.cpp -o /tmp/triangle_slice_audit
/tmp/triangle_slice_audit
~~~

输出 3D 行中的“free unsigned”只表示忽略符号的必要条件，不表示可由某种内外混合实现。4D 通过数是在首片轨道代表下的候选数，不是所有 81 位掩码的裸计数。

### 4. 三角扩张：每增加一个因子，将圆周点翻倍再添二

假设原有组合多面体 \(P\) 的平面仿射影像在单位圆盘内，至少三点不同圆周接触，其余原顶点像在圆内。先旋转和做正分母圆盘射影变换，像全进 \(x>0\)（见前一说明 §3）。将投影写为 \((x(u),y(u))\)，新多面体定义为
\[
Q=\{(u,z,t):u\in P,\quad z\ge-x(u),\quad t\ge0,\quad z+t\le x(u)\}.
\]
纤维的三个顶点是 \((+x,0),(-x,0),(-x,2x)\)，宽度始终严格正。任一非空旧面上选至多两个新不等式取等都可实现，且三新等式不相容，故面格确为 \(P\times\Delta_2\)。

令圆锥二次式 \(q(h,z,y)=z^2+y^2-h^2\)，用齐次方式投影新多面体：
\[
(h,z',y')=(1,z,y(u))+tW,\qquad W=(a,b,c).
\]
这里如果 \(a\ne0\)，不是直接把一个射影映射冒充仿射：将整个新原多面体先在正高度 \(1+at>0\) 的图中做同一个射影坐标变换（如以坐标 \(t'\!=t/(1+at)\) 及所有其余坐标一同归一化，它是可逆变换），再取线性组合给出上述除以 \(h\) 的仿射投影。全程原面格不变。

前两支分别给出原圆点和其镜像，二者因 \(x>0\) 不合。第三支 \(Z+tW\) 中 \(Z=(1,-x,y)\)，\(t=2x\)，其二次值改变量为
\[
 q(Z+2xW)-q(Z)=4x[y c-a+x(q(W)-b)].
\]
在右半圆弧取一对相邻的旧圆点，弦方程 \(\ell(x,y)=k_x x+k_y y-k_0=0\)。其他圆点在其同一严格侧。取一个足够小的非零 \(\alpha\)，令 \(a=\alpha k_0,\ c=\alpha k_y\)，选择 \(b\) 满足
\[
b^2-b+\alpha^2(k_y^2-k_0^2)-\alpha k_x=0
\]
且 \(b\to0\) 当 \(\alpha\to0\)。则方括号等于 \(\alpha\ell(x,y)\)。对于选中的两个圆点，第三支仍在圆上，其余旧圆点第三支可通过选符号全部移入圆内；原先严格圆内的点因连续性仍在内。正高度保留。被选的两个点在第三支都发生移动：若某点不动，则 \(W\) 与其岭上的 null 向量成比例；于是 \(q(W)=0\)，为了让另一点也在圆上会迫使它与另一个不同 null 向量 Lorentz 正交，矛盾。两新点各邻近一个原有点而不相等，取 \(|\alpha|\) 足够小时无其他重复。

若起始数据有理，可设 \(b=s\alpha\) 并取
\[
\alpha=\frac{s+k_x}{s^2+k_y^2-k_0^2},\qquad s\in\mathbb Q,\ s\to-k_x.
\]
分母在极限处严格正，因为 \(\ell=0\) 是真割线。圆盘预压缩与避开有限禁方向的旋转也可有理。因此
\[
 T_{\rm disk}(k+1)\ge2T_{\rm disk}(k)+2,\qquad
 T_{\rm disk}(k)\ge5\cdot2^{k-1}-2.
\]
这个构造内的不是正多边形，不能当作原猜想的上界或反例。

#### 允许圆外点时的 19 接触显式见证

使用 [上一说明](https://github.com/VonEquinox/Math/blob/main/research/regular-polygons/updates/FOUR_TRIANGLE_CIRCLE_ZH.md) §6 的双三角坐标，但取 \(c=-100\)、\(r=(c+3)/(c^2-8)<0\)。这样九点仍有八个不同圆点，惟第九 \(g\) 在圆外（\(q=-2r/3>0\)），所有高度严格正。投影先顺时针转 \(90^\circ\)，再用 \(t=3/5\) 的圆盘射影变换，得到 \(x>0\)。选择第三支的弦经过原初两个左侧点 \((-1,0),(-4/5,3/5)\) 的变换像。取
\[
 \alpha=-\frac{\|g\|^2-1}{4\,x_g\,\ell(g)}
\]
让原先圆外的 \(g\) 在第三支恰落到圆上。上述 \(b\) 方程的判别式经有理计算为 \(4130662438181327425/4110006972861235369>0\)；三个新增圆点的纵坐标为
\[
 8122345376/10156202851,\quad
 16283944324/34562492551,\quad
 -665704476/2138650249.
\]
三值互异，也不同于原先八圆点的任一纵坐标，所以前两支的 16 点加上第三支的三点得到 \(T(3)\ge19\)。核验脚本 §outside_19 直接由原数据重算判别式和坐标，不需要求出二次根；再接一层楔形所得 40 点下界可按下一节检查。

### 5. 40 接触及证据边界

19 点构造中的全部投影点（也包括圆外点）可以容于同一个半平面 \(x>-1\) 的坐标图。这可用所列参数对两个二次根中的近零根做有理隔离检查；更简单的是改令 \(c\to-\infty\) 并保持上述分支，此时构造三支的极限都落入圆盘且没有像为 \((-1,0)\)，故对充分大的 \(|c|\) 统一有 \(x>-1\)。不同圆点需以第 4 节的坐标检验排除有限个参数：前两个新增纵坐标与各旧坐标之差、第三个新增坐标与各旧坐标之差都是 \(c\) 的有理函数，在 \(c=-100\) 的严格不等式说明没有任何一个恒为零。于是可在充分大 \(|c|\) 避开这些有限值。进行正分母 boost（即使有旧点在圆外，圆依然保持），再做同一三角楔形并只要求上述两圆点继续在圆上，即至少 \(2\cdot19+2=40\)。不要求其他点仍在圆盘内。

复验器（`verify_triangle_wedge.py`）用有理数检查圆盘版本直至 \(k=6\) 和 19 点显式见证。邻近文献 [Rörig, Corollary 3.13](https://api-depositonce.tu-berlin.de/server/api/core/bitstreams/906dfc90-1781-4bbf-8b25-f86f35859966/content#page=54) 禁止把奇数多边形乘积的每个顶点都严格保留在平面影像中，但不直接给出部分圆周接触的这些界；已核对相关范围，未完全排除先例。三个或四个三角形的精确最大值仍未由这里确定。

## 方向五（圆内）：四弦共点的临界单位根圆弧

**已解决：共同交点在单位圆内部，八个端点互异时，最短包围弧精确为 \(11/30\) 周（132°）。** 圆外交点也有同跨度构造，但以下最优性不覆盖圆外。

### 1. 圆内问题的全局约化

圆心共点含对径点，包围弧至少半周。对非圆心交点，采用 [Poonen–Rubinstein 命题 1 和表 5](https://www-math.mit.edu/~poonen/papers/ngon.pdf)。表 5 的 12 个单参数族中，每个相邻间隔是参数的仿射函数。在表列开放参数范围内，每个间隔都严格小于 \(1/2\)：代入区间两端即可逐项核对，等于 \(1/2\) 的只可能落在被排除的端点。因此这些族的最短包围弧大于半周。

命题 1 的其余分母只可能为下列整数，使用完整清单而不预设哪些实际上出现：

\[
12,18,24,30,36,42,48,60,72,84,90,96,120,168,180,210,240,420.
\]

以下只需搜索不超过半周的候选。去掉最大的空隙，旋转使包围弧首端点指标为零；其余端点指标不超过 \(\lfloor n/2\rfloor\)。

### 2. 有限域筛查和圆分域验收

设 \(\zeta=\exp(2\pi i/n)\)。两个不同端点 \(u,v\) 的直线为 \(z+uv\bar z=u+v\)。定义 \(q_{ij}=\zeta^{i+j}\)、\(s_{ij}=\zeta^i+\zeta^j\)。以第一条线 \((0,b)\) 为基准，非平行弦的交点可由 \((s_{ij}-s_{0b})/(q_{ij}-q_{0b})\) 表示；它等于交点复坐标的共轭。圆内共点意味着端点两两交错，故只需察看
\[
0<i_1<i_2<i_3<b<j_1<j_2<j_3\le\lfloor n/2\rfloor,
\qquad (0,b),(i_1,j_1),(i_2,j_2),(i_3,j_3).
\]
任两端点交错的弦段有圆内交点，所以精确商等式加这套排序也充分。

在每个 \(n\) 取一个满足 \(p\equiv1\pmod n\) 的素数，向有限域中代入一个阶恰为 \(n\) 的元素。非零分母由不同的 \(n\) 次根之差构成，代入后仍非零；因此任何特征零的真共点必通过模筛。对模筛留下的 65 个候选，把叉乘差作为整数多项式除以 \(\Phi_n\)，仅保留两条余式均为零的 45 个。其最小 \(j_3/n\) 为 \(11/30\)。一个最小见证为
\[
n=30,\qquad (0,7),(2,8),(3,9),(4,11).
\]
该端点集的最大空隙是 \(19/30\)，故包围弧恰为 \(11/30\)，并非只是用了一条可能不最短的弧。

复验：把 C++ 和 Python 附录保存为 `interior_arc.cpp`、`verify_interior_arc.py`；编译 C++17，运行并将标准输出保存到脚本同目录的 `interior_arc_candidates.txt`；用装有 SymPy 的 Python 运行验证器。模筛仅用于加速，不以浮点距离或容差验收。

### 3. 同一端点集的圆外构造

另配为 \((0,4),(2,3),(7,11),(8,9)\)。旋转使角 \(66^\circ\) 为对称轴，第一与第三、第二与第四分别互为反射。前两条弦线与该轴相交的横坐标分别为 \(\cos24^\circ/\cos42^\circ\) 与 \(\cos6^\circ/\cos36^\circ\)。两值相等：积化和差将等价式化为
\(\cos12^\circ-\cos48^\circ=\cos36^\circ-1/2=\sin18^\circ\)。
比值大于 1，故四条支撑直线交于圆外。圆外版本的全局下界仍须另证；不能把 Poonen–Rubinstein 的圆内分类不加检验地转用。

## 方向五（圆外）：四条单位根弦的外部共点：已证范围与有限归约

取单位圆上八个不同的单位根，分成四对。要求四条**弦的延长直线**通过同一个有限点；四条不同共点直线自然两两不平行。以一整转为 $1$，用能覆盖八端点的最短闭圆弧长度作尺度。此处把交点在单位圆外的情形称为“外部”。若交点在线段内，则是另一问题；只能对那一类直接调用 Poonen–Rubinstein 的对角线相交分类。八端点互异又排除了位于单位圆本身的共同点。

### 1. 一个 $11/30$ 转的精确外部构造

取 $z=e^{2\pi i/30}$，令 $a,b$ 表示根 $z^a,z^b$。四对为
$$
(0,4),\quad(2,3),\quad(7,11),\quad(8,9).
$$
端点依次为 $0,2,3,4,7,8,9,11$，最短闭覆盖弧长 $11/30=132^\circ$，因为补弧 $19/30$ 是唯一最大间隙。四个端点和模 $30$ 分别为 $4,5,18,17$，所以四线两两不平行。

弦的直线方程为 $p+z^{a+b}\bar p=z^a+z^b$，故共点由三行式 $[1,z^{a+b},z^a+z^b]$ 的行列式判别。固定前两行，与第三、第四行所得行列式分别为
$$
z^5(z-1)^3(1+z+\cdots+z^6)\Phi_{30}(z),\qquad
z^5(z-1)^3(z+1)(z^2-z+1)(z^2+z+1)\Phi_{30}(z),
$$
均精确为零。第二列前两行之差非零，故它们给唯一有限共同点。这两条弦不交叉，故共同点在单位圆外。构造在经过圆心、极角 $11\pi/30$ 的直线下对称。

### 2. 有单位根对称轴的外部情况：精确最小值 $11/30$

假设共同点 $P$ 的极角是 $2\pi$ 的有理倍数（等价于绕 $OP$ 作镜像保持所有单位根）。沿单位根旋转可令 $P=p>1$ 在实轴。只需考虑覆盖弧短于半圆，否则 $11/30$ 下界平凡。这样的弧不含直径两端，所以每条弦的两个端点要么同在实轴上方，要么同在下方。

为明确近远端的范围，在正半圆用极角 $0<a<b<\pi$。利用半角参数 $t=\tan(\theta/2)$，圆参数是 $(1+it)/(1-it)$。将两个参数代入 $z+w=p(1+zw)$，得
$$
\tan(a/2)\tan(b/2)=\frac{p-1}{p+1}.
$$
因此对每条弦，近端绝对极角小于 $\tau=\arccos(1/p)<\pi/2$，远端大于 $\tau$；下方同理。除以 $w$ 后，原式变成
$$
z+w^{-1}=p^{-1}(1+zw^{-1}),
$$
即反射任一端点后，新弦经过圆内点 $p^{-1}$。

若四条外部弦全在实轴同一侧，逐条反射近端或远端，共得到八条不同的单位根弦通过 $p^{-1}$。不同性可由正负角并结合近远端分界直接核查：每条弦的两种选择将大于 $\tau$ 的端点分别留在两侧，且原同一侧的各远端互异。这个共同点不是圆心，与 [Poonen–Rubinstein](https://arxiv.org/abs/math/9508209) 的非中心内交点最多七弦结论矛盾。因此两侧各有一条弦。

一个长度小于 $\pi$ 的覆盖弧含有两侧的近端，必经正实轴。否则需经负实轴，从两侧近点出发的长度至少 $2\pi-2\tau>\pi$。把它写成 $[-A,B]$，两侧各含一条弦，所以 $A,B>\tau$。对每条弦现在只反射**近端**，远端留在原侧；所有新端点仍在同一覆盖弧内。近端映射一一对应，不会和远端碰撞，故八端点仍互异。得到同弧上的四条单位根弦在内部共点。由独立的内交点严密下界 $11/30$，外部有单位根对称轴的情形也不能更短。第 1 节达到它。

这一归约不能直接处理极角未知是否为有理倍数的点。它没有证明有界弧内所有外部高重共点都是轴向的。

### 3. 所有外部情况的统一但较弱下界：闭弧 $4/35$ 不可能

圆外点的 secant involution 在圆周上反转定向。证明可把交点旋转成 $p>1$ 并使用半角参数，映射 $t\mapsto c/t$ 的导数为 $-c/t^2$，其中 $c=(p-1)/(p+1)>0$；在射影直线接续。若八点沿短弧依次标号 $0,\ldots,7$，一一反转循环顺序且没有固定端点的配对必为 $i\mapsto j-i\bmod8$，其中 $j\in\{1,3,5,7\}$。

对任意三弦的上述行列式，展开共有十二个带有符号的三元乘积。因此频率差由六个端点角度的三项和之差给出。我们使用 [Conway–Jones 定理](https://doi.org/10.4064/aa-30-3-229-240)：一个至多 12 项的极小有理系数单位根零和，除去公共相位后，根的比值阶数 $q$ 平方自由，且 $\sum_{p\mid q}(p-2)\le10$。故 $\varphi(q)/q\ge(1/2)(2/3)(4/5)(6/7)=8/35$。先收集相同频率的项，若频率总展开跨度小于 $8/35$ 转而存在非平凡零和，则选一个在不同频率上的极小零和。除以最低相位后，是用非负指数且次数小于 $\varphi(q)$ 的非零有理多项式评价在本原 $q$ 次根上，矛盾。故这样的零和在每个频率上系数分别抵消。

设连续正间隙为 $g_1,\ldots,g_7$，总弧长 $L=\sum g_i$。展开单项的频率是各端点角度之和；$g_i$ 所乘系数是该单项下标中有几个至少等于 $i$。对每一空隙取十二单项系数的极差 $w_i$，频率总跨度至多 $\sum w_i g_i$。对前三种中容易处理的情形，任选如下；对 $j=3$ 同时用两行。

| $j$ | 三弦 | 按间隙的系数极差 |
|---|---|---|
| 1 | (2,7), (3,6), (4,5) | (0,0,1,2,1,2,1) |
| 5 | (0,5), (1,4), (2,3) | (1,2,1,2,1,0,0) |
| 7 | (1,6), (2,5), (3,4) | (0,1,2,1,2,1,0) |
| 3 | (0,3), (1,2), (4,7) | (1,2,3,2,1,1,1) |
| 3 | (0,3), (4,7), (5,6) | (1,1,1,2,3,2,1) |

前 3 行极差至多 2 且至少一项小于 2。最后两行的平均也如此，故至少有一行频率跨度严格小于 $2L$。于是当 $L\le4/35$，这三弦行列式的频率必逐项抵消，成为把端点替换为形式幂 $t^{a_i}$ 后仍恒为零的实函数。

这种形式恒等式与真实不平行矛盾。把这三弦端点写成 $a_i<b_i$，重排使 $p_i=a_i+b_i$ 满足 $p_1<p_2<p_3$。令 $s_i=t^{a_i}+t^{b_i}, q_i=t^{p_i}$。若三行式恒为零，比较
$$
(s_2-s_1)/(q_2-q_1)=(s_3-s_1)/(q_3-q_1)
$$
在 $t\downarrow0$ 时的最低幂与符号，两分母的最低幂都是 $-t^{p_1}$，所以 $a_1$ 必是三个近端里最小的，否则两分子的最低次不同。再在展开式 $q_3s_2-q_2s_3+q_1(s_3-s_2)+s_1(q_2-q_3)$ 中比较最低幂。候选仅有 $p_1+\min(a_2,a_3)$ 与 $p_2+a_1$，前两项严格较高。要抵消必须 $a_2<a_3$ 且 $p_1+a_2=p_2+a_1$，迫使 $b_1=b_2$，和端点互异矛盾。在短弧中，真实不平行确实保证各端点和不相等。

因此对不限制极轴的外部情况，目前证明
$$
4/35 \le \inf L \le 11/30,\quad \text{任何实际 } L>4/35.
$$
特别地，本节只划出一个严格禁区，没有证明全体外部极值为 $11/30$。

### 4. 若有更短外部例子，可以在有限整数域内找见

给出比无界穷举更强的全阶数归约，但未运行其完整范围。令最左端 $x_0=0$，其余端点按角度递增，且 $x_7<11/30$。目标配对只有上面四个。任选前两条弦，分别连第三、四条给两个 12 项行列式，共点等价于两式为零。将每个式子的真实零和分为极小有理系数子零和，分组保留原展开的 12 个带号项（相位重复仍可分组）。按 [Mann 定理](https://doi.org/10.1112/S0025579300005210)，同组每项相对组首的相位差为 $n/2310$，因为 $2310=2\cdot3\cdot5\cdot7\cdot11$ 是小于等于 12 的所有素数之积。此等式在一段有界区间内取值，整数 $n$ 仅有限多种。在代码中只保留能使带号系数的 $\Phi_{2310}$ 商环精确和为零的分组。

每组相位条件是整数线性行：系数在 $\{-1,0,1\}$，至多六非零，右端分母整除 2310。加入端点正间隙、两两不同端点和（符号逐一选定）、弧长严格小于 $11/30$。将每个严格不等式替成留有同一正余量 $\varepsilon$ 的弱不等式；并取 $0\le\varepsilon\le1$。可行性存在时最大余量为正；变量有界，故在线性系统某个顶点取到。对 7 个角变量和 1 个余量变量的 8 个独立活跃行，欧氏范数都至多 $\sqrt6$：相位行至多六项，端点和差行至多四项加一个余量。由 Hadamard 及 Cramer，顶点角度共同分母整除 $2310d$，其中正整数 $d\le6^4=1296$。顶点保持正余量并保留两个块零和，故也是一个真正反例。

这证明：若某处有 $L<11/30$ 的外部配置，则在某个 $2310d$ 网格（$1\le d\le1296$）已经有；也可直接把相位分组及线性系统当成待验证的有限枚举，无需构造数百万边形。仅检查 Poonen–Rubinstein 内部分类列出的 18 个例外阶数不够覆盖外部情形。


### 5. 已运行的有限阶数复验

对每个 $8\le N\le420$，以及 $N=480,504,540,600,630,720,840,1260,2520$，把左端旋转到 0，枚举与 0 相连的弦，再把剩余候选弦按交点参数分组。只枚举图上跨度 $\le11N/30$。初筛在一个素域做：选 $p\equiv1\bmod N$ 及其中的本原 $N$ 次根 $t$，送 $\zeta_N\mapsto t$。这是一条 $\mathbb Z[\zeta_N]$ 到 $\mathbb F_p$ 的同态，因为 $p\nmid N$ 时本原 $N$ 次根使 $\Phi_N$ 为零。不同端点和在该域中仍对应不同的根，故两弦交点参数的分母不会因模 $p$ 意外变零。真共点必保留；偶合的假候选再由整数 $\Phi_N$ 余数剔除。

该范围得到 121 个有限域候选、22 个精确例子，所有精确例子都等于 $11/30$，来自上述正 30 网格构造在倍数网格中的同一放置（待读者不把重复网格当作 22 种本质构造）。这个复验没有覆盖第 4 节的全局归约范围，因此不支持把一般外部最小值宣称为 $11/30$。

在本目录运行：

~~~sh
g++ -O3 -std=c++17 exterior_arc_screen.cpp -o /tmp/ext_arc
/tmp/ext_arc 420 480 504 540 600 630 720 840 1260 2520 >exterior_arc_candidates.txt
python3 verify_exterior_arc.py  # requires SymPy
~~~

## 附录：可逐个保存的复验源文件

### construct_ico.py

```python
"""Icosidodecahedron exact vertices, facets, and incidence. Pairs stand for a+bφ."""
from itertools import product, combinations
from math import sqrt
import json
from pathlib import Path

O=(0,0); U=(1,0); PHI=(0,1)
def add(x,y):return (x[0]+y[0],x[1]+y[1])
def neg(x):return (-x[0],-x[1])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 a,b=x;c,d=y
 return (a*c+b*d,a*d+b*c+b*d)
def sign(x):
 a,b=x
 u,v=2*a+b,b
 if u==0 or v==0 or (u>0)==(v>0):return ((u+v)>0)-((u+v)<0)
 if u>0:return (u*u>5*v*v)-(u*u<5*v*v)
 return (5*v*v>u*u)-(5*v*v<u*u)
def dot(x,y):
 z=O
 for a,b in zip(x,y):z=add(z,mul(a,b))
 return z
def cross(x,y):return tuple(sub(mul(x[(i+1)%3],y[(i+2)%3]),mul(x[(i+2)%3],y[(i+1)%3])) for i in range(3))
def diff(x,y):return tuple(sub(a,b) for a,b in zip(x,y))
def fl(x):return x[0]+x[1]*(1+sqrt(5))/2
def build():
 vs=[]
 for i,sgn in product(range(3),(-2,2)):
  v=[O]*3
  v[i]=(0,sgn);vs.append(tuple(v))
 for s in product((-1,1),repeat=3):
  v=((s[0],0),(0,s[1]),(s[2],s[2]))
  vs.extend(v[i:]+v[:i] for i in range(3))
 fs={}
 for a,b,c in combinations(range(30),3):
  n=cross(diff(vs[b],vs[a]),diff(vs[c],vs[a]))
  if all(x==O for x in n):continue
  h=dot(n,vs[a])
  sts=[sub(h,dot(n,x)) for x in vs]
  sgn={sign(x) for x in sts}
  if sgn=={0,1} or sgn=={0,-1}:
   if -1 in sgn:sts=[neg(x) for x in sts];n=tuple(neg(x) for x in n);h=neg(h)
   support=tuple(i for i,v in enumerate(sts) if v==O)
   fs.setdefault(support,(n,h,sts))
 assert len(vs)==len(set(vs))==30
 assert len(fs)==32
 assert sorted(map(len,fs.keys()))==[3]*20+[5]*12
 return vs,fs
if __name__=='__main__':
 vs,fs=build()
 # Regenerate rather than trust a rounded floating-point slack table.
 Path(__file__).with_name('ico_exact.json').write_text(json.dumps({'vertices':vs,'facets':list(fs),'S':[v[2] for v in fs.values()]})+'\n')
```

### reflection_search.py

```python
"""Exact H3-root folding search. Does not infer lower bounds for unrestricted xc."""
from construct_ico import *
from collections import deque,Counter
from heapq import heappush,heappop
from itertools import count

vs,F=build(); fs=list(F); norms=[F[f][0] for f in fs]
vi={v:i for i,v in enumerate(vs)}; fi={f:i for i,f in enumerate(fs)}
P=[]
for rt in vs:
 i=next(j for j,q in enumerate(rt) if q!=O)
 if sign(rt[i])<0: continue
 p=[]
 for v in vs:
  u=mul(dot(v,rt),(2,-1))
  t=[]
  for d,r in zip(v,rt):
   w=mul(u,r)
   assert w[0]%2==w[1]%2==0
   t.append(sub(d,(w[0]//2,w[1]//2)))
  p.append(vi[tuple(t)])
 q=[fi[tuple(sorted(p[i] for i in f))] for f in fs]
 rs=[sign(dot(rt,n)) for n in norms]
 cs=[sign(dot(rt,v)) for v in vs]
 P.append((tuple(q+p),rs,cs))
assert len(P)==15
ID=tuple(range(32))+tuple(range(30))
G={ID};free=[ID]
while free:
 h=free.pop()
 for g,_,_ in P:
  t=tuple(g[c+(i//32)*32] for i,c in enumerate(h))
  if t not in G:G.add(t);free.append(t)
assert len(G)==120

def tables(p, n):
 return tuple(tuple(sum(1<<p[i] for i in range(j,min(n,j+6)) if k & (1<<(i-j))) for k in range(64)) for j in range(0,n,6))
def action(T, m):
 out=0
 for a in T:
  out|=a[m&63]
  m>>=6
  if not m:break
 return out
Gtab=[(tables(g[:32],32),tables(g[32:],30)) for g in G]
def canonical(a,b):
 return min((action(R,a),action(C,b)) for R,C in Gtab)
def mask(xs, s):return sum(1<<i for i,x in enumerate(xs) if x==s)
moves=[]
for idx,(g,rs,cs) in enumerate(P):
 dr,dc=mask(rs,-1),mask(cs,-1)
 moves.append((idx,tables(g[:32],32),tables(g[32:],30),dr,mask(rs,1),dc,mask(cs,1)))
def search(cap=12):
 Sfull=(1<<32)-1,(1<<30)-1
 E=[(0,Sfull)]
 dist={Sfull:0}
 history={}
 stats=Counter()
 best=100
 caps=Counter()
 candidates=[]
 while E:
  d,(a,b)=heappop(E)
  if dist[a,b]!=d:continue
  stats[d]+=1
  f=min(a.bit_count(),b.bit_count())
  if d+f<best:
   best=d+f
   print('best',best,'cost',d,'shape',(a.bit_count(),b.bit_count()),'state',(a,b),flush=True)
  if d>cap:break
  caps[d,f]+=1
  if d+f>11 and d<=10 and a.bit_count()<=10 and b.bit_count()<=10:
   candidates.append((d,a,b))
  for idx,R,C,dr,pr,dc,pc in moves:
   k=bool(a&dr and b&pc)+bool(a&pr and b&dc)
   if d+k>cap:continue
   t=((a&~dr)|action(R,a&dr),(b&~dc)|action(C,b&dc))
   if t==(a,b):continue
   u=canonical(*t)
   nd=d+k
   if nd<dist.get(u,100):
    dist[u]=nd;heappush(E,(nd,u));history[u]=((a,b),idx)
 print('stats',sorted(stats.items()),'fringe',sorted(caps.items()),flush=True)
 print('candidate small shapes',len(candidates),flush=True)
 Path(__file__).with_name('reflection_fringe.json').write_text(json.dumps({'best':best,'candidates':candidates,'states':len(dist),'all':[[d,a,b] for (a,b),d in sorted(dist.items(),key=lambda t:t[1])]})+'\n')
if __name__=='__main__':search()
```

### residual_screen.py

```python
"""Rank screens for the exact root-fold fringe, with optional non-certificate MILP exploration."""
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from construct_ico import *
here=Path(__file__).parent

def div(x,y):
 a,b=y
 norm=a*a+a*b-b*b
 assert norm
 u,v=mul(x,(a+b,-b))
 return Q(u,norm),Q(v,norm)

def matrix_rank(a):
 a=[list(row) for row in a]
 n,m=len(a),len(a[0]); lead=0
 for j in range(m):
  piv=next((i for i in range(lead,n) if a[i][j]!=O),None)
  if piv is None:continue
  a[piv],a[lead]=a[lead],a[piv]
  for i in range(lead+1,n):
   if a[i][j]==O:continue
   z=div(a[i][j],a[lead][j])
   a[i][j:]=[sub(v,mul(z,w)) for v,w in zip(a[i][j:],a[lead][j:])]
  lead+=1
 return lead

def smaller_screen():
 original=json.loads((here/'ico_exact.json').read_text())['S']
 states=json.loads((here/'reflection_fringe.json').read_text())['all']
 residual_list=[]
 tally=Counter()
 for d,B,C in states:
  if d>11:continue
  S=[[tuple(original[i][j]) for j in range(30) if C>>j&1] for i in range(32) if B>>i&1]
  r=matrix_rank(S)
  if d+r>11:tally[d,'rank']+=1;continue
  residual_list.append((d,B,C,S,r))
  tally[d,'remain']+=1
 print(sorted(tally.items()),flush=True)
 return residual_list
if __name__=='__main__':smaller_screen()
```

### residual_rrcb.py

```python
"""Exact refined covering DFS for tiny residuals; MILP scouting separate."""
from residual_screen import *
from itertools import combinations
from functools import lru_cache
from time import monotonic

def rects(S):
 n,m=len(S),len(S[0]); b=[sum((v!=O)<<j for j,v in enumerate(row)) for row in S]
 r={(1<<m)-1}
 for u in b:r|={x&u for x in r}
 pairs=[(sum(((v&u)==v)<<i for i,u in enumerate(b)),v) for v in r if v]
 return [(u,v) for u,v in pairs if u]

def constraints(S,rect):
 masks={}
 for i,row in enumerate(S):
  for j,q in enumerate(row):
   if q!=O:masks[i,j]=sum(((u>>i&v>>j)&1)<<k for k,(u,v) in enumerate(rect))
 double=set()
 for (i,j),(k,l) in combinations(masks,2):
  if i!=k and j!=l and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0:
   double.add(masks[i,j]|masks[k,l])
 def minimal(C):
  keep=[]
  for x in sorted(set(C),key=int.bit_count):
   if not any((v&x)==v for v in keep):keep.append(x)
  return keep
 two=minimal(double)
 one=minimal(masks.values())
 return one,two

def exact_search(one,two,k,t=1.0):
 n=0
 end=monotonic()+t
 @lru_cache(None)
 def f(one,two,k):
  nonlocal n
  n+=1
  if n%2048==0 and monotonic()>end:raise TimeoutError()
  if not(one or two):return ()
  if k<=0:return None
  if two and k<2:return None
  # disjoint constraints bound total number, prioritize demand two.
  packing=0; seen=0
  for j,C in ((2,two),(1,one)):
   for x in sorted(C,key=int.bit_count):
    if not (seen&x):
     seen|=x;packing+=j
  if packing>k:return None
  pool=min(one+two,key=int.bit_count)
  S=[]
  a=pool
  while a:
   q=a&-a;a-=q
   score=sum(bool(q&x) for x in one+two)
   S.append((-score,q))
  for _,q in sorted(S):
   rem=tuple(sorted(set(x for x in one if not x&q) | set(x for x in two if x&q)))
   t2=tuple(x for x in two if not x&q)
   t=f(rem,t2,k-1)
   if t is not None:return (q.bit_length()-1,*t)
  return None
 try:
  r=f(tuple(sorted(one)),tuple(sorted(two)),k)
  return ('SAT' if r is not None else 'UNSAT'),n,r
 except TimeoutError:return 'unknown',n,None

if __name__=='__main__':
 W=smaller_screen()
 results=[]
 for d,B,C,S,r in W:
  if not (4<=d<=7):continue
  rect=rects(S)
  one,two=constraints(S,rect)
  ans=exact_search(one,two,11-d,1.0)
  results.append({'d':d,'B':B,'C':C,'rank':r,'size':(len(S),len(S[0])),'rect_count':len(rect),'constraints':[len(one),len(two)],'ans':ans})
  print(results[-1],flush=True)
 (here/'residual_rrcb.json').write_text(json.dumps(results)+'\n')
```

### residual_rrcb_fast.py

```python
"""Faster exact RRCB branch search with bitset state. A timeout is never UNSAT."""
from residual_rrcb import *
from functools import lru_cache
import argparse

def fast(one,two,k,t=10):
 # Constraint ordering by least number of touching rectangles.
 con=sorted(set(one)|set(two),key=lambda x:(x.bit_count(),x))
 ix={x:i for i,x in enumerate(con)}
 tbit=sum(1<<ix[x] for x in two)
 obit=sum(1<<ix[x] for x in one)&~tbit
 nrect=max(con).bit_length()
 b=[0]*nrect
 for i,rect in enumerate(con):
  while rect:
   j=rect&-rect;rect-=j;b[j.bit_length()-1]|=1<<i
 n=0
 end=monotonic()+t
 @lru_cache(150_000)
 def f(one,two,k):
  nonlocal n
  n+=1
  if n%1024==0 and monotonic()>end:raise TimeoutError
  todo=one|two
  if not todo:return ()
  if k<(2 if two else 1):return None
  # Disjoint quotas are certified lower bound; stop as soon as > k.
  taken=0
  use=0
  tt=two
  while tt:
   q=tt&-tt;tt^=q
   s=con[q.bit_length()-1]
   if not s&taken:
    use+=2
    if use>k:return None
    taken|=s
  tt=one
  while tt:
   q=tt&-tt;tt^=q
   s=con[q.bit_length()-1]
   if not s&taken:
    use+=1
    if use>k:return None
    taken|=s
  choice=con[(todo&-todo).bit_length()-1]
  variants=[]
  while choice:
   q=choice&-choice;choice^=q
   j=q.bit_length()-1;h=b[j]&todo
   variants.append((h.bit_count(),h,j))
  maximal=[]
  for _s,h,j in sorted(variants,reverse=True):
   if any(h&i==h for i in maximal):continue
   maximal.append(h)
   A=(one&~h)|(two&h)
   B=two&~h
   a=f(A,B,k-1)
   if a is not None:return (j,*a)
  return None
 try:
  r=f(obit,tbit,k)
  if r is not None:
   assert all(sum(bool(1<<i&x) for i in r)>=1 for x in one)
   assert all(sum(bool(1<<i&x) for i in r)>=2 for x in two)
  return ('SAT' if r is not None else 'UNSAT'),n,r
 except TimeoutError:
  return 'unknown',n,None

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--time',type=float,default=20);ap.add_argument('--cost',nargs='*',type=int,default=[4,5]);args=ap.parse_args()
 W=smaller_screen()
 for d,B,C,S,r in W:
  if d not in args.cost:continue
  rect=rects(S)
  one,two=constraints(S,rect)
  x=fast(one,two,11-d,args.time)
  print({'d':d,'B':B,'C':C,'size':(len(S),len(S[0])),'rect_count':len(rect),'ans':x},flush=True)
```

### verify_upper_12.py

```python
"""A short exact upper bound with three H3 reflections, then six distinct columns."""
from reflection_search import *
from residual_screen import div
from itertools import product

roots=[rt for rt in vs if sign(next(q for q in rt if q!=O))>0]
assert len(roots)==len(P)==15
NT=[tuple(div(x,F[f][1]) for x in F[f][0]) for f in fs] # h_f>0
SL=[[sub(U,dot(n,v)) for v in vs] for n in NT]
ONE=U
assert all(sign(z)>=0 for s in SL for z in s)

def fold_chain(steps):
 rows=list(range(32)); cols=list(range(30)); prods=[]
 for i in steps:
  p,rs,cs=P[i]; root=roots[i]
  n2=dot(root,root)
  for s in (1,-1):
   a=[div(mul((2,0),mul((s,0),dot(NT[rr],root))),n2) if rs[rr]==s else O for rr in rows]
   b=[mul((-s,0),dot(vs[cc],root)) if cs[cc]==-s else O for cc in cols]
   if not(any(z!=O for z in a) and any(z!=O for z in b)):continue
   prods.append((a,b))
  rows=[p[rr] if rs[rr]<0 else rr for rr in rows]
  cols=[p[32+cc] if cs[cc]<0 else cc for cc in cols]
 for cc0 in sorted(set(cols)):
  a=[SL[rr][cc0] for rr in rows];b=[ONE if cc==cc0 else O for cc in cols]
  prods.append((a,b))
 return rows,cols,prods

def main():
 for steps in product(range(15),repeat=3):
  rows=list(range(32));cols=list(range(30))
  for k in steps:
   p,rs,cs=P[k];rows=[p[j] if rs[j]<0 else j for j in rows];cols=[p[32+j] if cs[j]<0 else j for j in cols]
  if len(set(cols))==6 and len(set(rows))==7:break
 else:raise AssertionError('missing witness')
 rows,cols,prods=fold_chain(steps)
 assert len(prods)==12
 assert all(sign(z)>=0 for a,b in prods for z in a+b)
 for i,j in product(range(32),range(30)):
  tot=O
  for a,b in prods:tot=add(tot,mul(a[i],b[j]))
  assert tot==SL[i][j]
 print('12 width replay PASS, mirror indices:',steps,'unscaled root normals:',[roots[i] for i in steps])
 print('residual facet and vertex indices:',sorted(set(rows)),sorted(set(cols)))
if __name__=='__main__':main()
```

### replay_scope.py

```python
"""Strict scope replay for ICOSI_FOLD_AUDIT.md. Run with python -B, no -O."""
from collections import Counter
from pathlib import Path
from reflection_search import action, Gtab, search
from residual_rrcb_fast import *
from verify_upper_12 import fold_chain, main as upper, SL
H=Path(__file__).parent

def replay():
 if not __debug__:raise RuntimeError('run assertions enabled')
 original=json.loads((H/'ico_exact.json').read_text())['S']
 fresh=list(v[2] for v in build()[1].values())
 assert [[list(x) for x in row] for row in fresh]==original
 upper()
 rows,cols,_=fold_chain((0,1,2))
 good=[(i, j) for i,j in zip(sorted(set(rows))[:6],(3,28,5,27,29,1))]
 for i,j in good: assert sign(SL[i][j])>0
 for (i,j),(k,l) in combinations(good,2):assert mul(SL[i][l],SL[k][j])==O
 print('six-cell fooling set PASS')
 search(cap=11)
 allstates=json.loads((H/'reflection_fringe.json').read_text())['all']
 assert Counter(d for d,_,_ in allstates)=={0:1,2:1,4:4,5:2,6:16,7:14,8:55,9:47,10:69,11:48}
 closed4={(53675787,541685),(118167311,1594837)}
 contain=(252645151,35420629)
 needed=(121308943,68703189)
 U,V=contain
 p,q=118167311,1594837
 assert any((action(a,p)&U)==action(a,p) and (action(b,q)&V)==action(b,q) for a,b in Gtab)
 n_closed=Counter()
 n_nodes=Counter()
 for d,B,C in allstates:
  S=[[tuple(original[i][j]) for j in range(30) if C>>j&1] for i in range(32) if B>>i&1]
  if d>=8:
   assert d+matrix_rank(S)>11
  elif 5<=d<=7 or (d==4 and (B,C) in closed4):
   rect=rects(S)
   one,two=constraints(S,rect)
   ans,num,_=fast(one,two,11-d,180.)
   if ans!='UNSAT':raise RuntimeError(f'refined covering verification did not finish: {d} {B} {C} {ans}')
   n_nodes[d]+=num
  elif d==4 and (B,C)==contain: pass
  elif (d==4 and (B,C)==needed) or d in (0,2):continue
  else:raise AssertionError((d,B,C))
  n_closed[d]+=1
 assert n_closed=={4:3,5:2,6:16,7:14,8:55,9:47,10:69,11:48}
 print('audited closed states:',dict(sorted(n_closed.items())), 'beyond exact upper control: not global')
 print('exact refined-cover recursion nodes:',dict(sorted(n_nodes.items())))
if __name__=='__main__':replay()
```

### triangle_slice_audit.cpp

```cpp
// Exact support audit for circular shadows of three and four triangles.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <vector>
#include <unordered_set>
#include <functional>
#include <iomanip>
using namespace std;
using M=uint32_t;
int pc(M a){return __builtin_popcount(a);}
const M ALL=(1u<<27)-1;
struct Cube{M m,e;};
vector<Cube> cubes3;
array<M,9> slice3{};
vector<M> any3[9], disk3[9];
unordered_set<M> lookupAny[9], lookupDisk[9];
int audit3(){
 for(int p=0;p<3;p++)for(int q=0;q<3;q++)for(int r=0;r<3;r++){
  Cube u{0,0};
  for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int c=0;c<3;c++){
   M d=1u<<(9*a+3*b+c);
   slice3[a]|=d;slice3[3+b]|=d;slice3[6+c]|=d;
   if(a==p||b==q||c==r)continue;
   int t=(a>p? a-1:a)+(b>q? b-1:b)+(c>r? c-1:c);
   u.m|=d;if(t%2==0)u.e|=d;
  }
  cubes3.push_back(u);
 }
 for(M u=1;u<=ALL;++u){
  int h=pc(u);
  if(h<3||h>8)continue;
  int bound=27-h;
  for(int i=0;i<3;++i){
   int l=0;for(int j=0;j<3;++j)if(!(u&slice3[3*i+j]))l+=3;
   bound=min(bound,27-h-l);
  }
  if(bound<19)continue;
  bool ok=true,disk=true;
  for(auto [m,e]:cubes3){
   M w=m&u;
   if(pc(w)==1){ok=false;break;}
   if(w&&((w&e)==0||(w&~e)==0))disk=false;
  }
  if(!ok)continue;
  any3[h].push_back(u);lookupAny[h].insert(u);
  if(disk){disk3[h].push_back(u);lookupDisk[h].insert(u);}
 }
 for(int h=3;h<=8;h++)cout<<"3D "<<h<<" free unsigned="<<any3[h].size()<<" disk="<<disk3[h].size()<<'\n';
 return 0;
}
M permute(M x,array<int,3> cs,array<array<int,3>,3> ps){
 M out=0;
 for(int i=0;i<27;i++)if(x&(1u<<i)){
  int v[3]={i/9,i/3%3,i%3}, val=0;
  for(int a=0;a<3;a++)val=3*val+ps[a][v[cs[a]]];
  out|=1u<<val;
 }
 return out;
}
vector<M> representatives(const vector<M>& X){
 vector<M> rep;
 unordered_set<M> seen;
 vector<array<int,3>> perms;
 array<int,3> a{0,1,2};
 do{perms.push_back(a);}while(next_permutation(a.begin(),a.end()));
 for(M x:X)if(!seen.count(x)){
  rep.push_back(x);
  for(auto c:perms)for(auto p:perms)for(auto q:perms)for(auto r:perms)
   seen.insert(permute(x,c,{p,q,r}));
 }
 return rep;
}
array<array<M,9>,1<<9> table[3];
M insert(M x,int axis,int value){
 M y=0;
 for(int i=0;i<27;i++)if((x>>i&1)&&((axis==0?i/9:axis==1?i/3%3:i%3)==value)){
  int j=(axis==0?i%9:axis==1?i/9*3+i%3:i/3);
  y|=1u<<j;
 }
 return y;
}
int cube3sum(M x){return 27-pc(x);}
bool consistent(array<M,3> layers,bool disk){
 for(int axis=0;axis<3;axis++)for(int v=0;v<3;v++){
  M a=insert(layers[0],axis,v)|(insert(layers[1],axis,v)<<9)|(insert(layers[2],axis,v)<<18);
  int h=pc(a);
  if(h<5||h>8)return false;
  if(!(disk?lookupDisk[h]:lookupAny[h]).count(a))return false;
 }
 return true;
}
bool signable(array<M,3> a){
 int id[81],n=0;
 for(int i=0;i<81;i++)id[i]=(a[i/27]>>(i%27)&1)?n++:-1;
 vector<pair<M,M>> cls;
 for(int axis=0;axis<4;axis++)for(int v=0;v<3;v++)
 for(auto [m,e]:cubes3){
  M U=0,V=0;
  for(int i=0;i<27;i++)if(m>>i&1){
   int w[3]={i/9,i/3%3,i%3},k=0,index=0;
   for(int j=0;j<4;j++)index=3*index+(j==axis?v:w[k++]);
   if(id[index]>=0){ M bit=1u<<id[index];U|=bit;if(e>>i&1)V|=bit; }
  }
  if(U) cls.emplace_back(U,V);
 }
 // Unit propagation on the two forbidden monochromatic assignments per cube.
 function<bool(M,M)> dfs=[&](M done,M vals){
  for(;;){
   M f=0,v=0;
   for(auto [s,e]:cls){
    M d=s&done, c=d&(vals^e), left=s&~done;
    if(!left){if(!c||c==d)return false;continue;}
    if(pc(left)==1){
     if(!c||c==d){
      M want=(!c?(~e&left):(e&left));
      if((f&left)&&((v&left)!=want))return false;
      f|=left;v|=want;
     }
    }
   }
   if(!f)break;
   done|=f;vals|=v;
  }
  if(pc(done)==n)return true;
  M free=((1u<<n)-1)&~done, bit=free&(-free);
  return dfs(done|bit,vals)||dfs(done|bit,vals|bit);
 };
 return dfs(1,0);
}
void print(array<M,3> a){
 for(int s=0;s<3;s++) for(int i=0;i<27;i++)if(a[s]>>i&1)
  cout<<s<<i/9<<i/3%3<<i%3<<",";
 cout<<"\n";
}
int main(){
 audit3();
 for(auto [h,i,j,disk]:{array<int,4>{5,5,5,0},{5,5,6,0},{5,5,7,0},{5,6,6,0},{6,6,6,1},{5,5,8,0},{5,6,7,0},{6,6,6,0},{6,6,7,1}}){
  auto &A=disk?disk3[h]:any3[h]; auto &B=disk?disk3[i]:any3[i]; auto &C=disk?disk3[j]:any3[j];
  auto reps=representatives(A);
  int count=0,sgn=0;
  array<M,3> witness{};
  for(M x:reps)for(M y:B)for(M z:C){
   if(i==j&&y>z)continue;
   array<M,3> a{x,y,z};
   if(!consistent(a,disk))continue;
   count++;
   if(disk||signable(a)){sgn++;witness=a;}
  }
  cout<<"4D sizes "<<h<<i<<j<<" disk="<<disk<<" orbit reps of layer0="<<reps.size()<<" joint="<<count<<" signed="<<sgn<<" witness=";
  print(witness);
 }
}
```

### verify_triangle_wedge.py

```python
"""Exact certificates for the triangle recurrence and a 19-contact example.

Wedge geometry and the two-block base projection are justified in the proof.
The main arithmetic uses Fraction. The unrestricted 19-contact example uses
one quadratic radical, but its existence is proved by a positive discriminant;
projected heights and the distinguishing projected y values are rational.
"""
from fractions import Fraction as F
from itertools import combinations
from verify_circle_doubling import base_points, squared


def boost(points):
    for n in range(len(points)+1):
        a,b=F(1-n*n,1+n*n),F(2*n,1+n*n)
        rot=[(a*x-b*y,b*x+a*y) for x,y in points]
        if min(x for x,y in rot)>-1:
            break
    else:
        raise ValueError("unable to find a positive boost for these points")
    n=2
    while F(n*n-1,n*n+1)<=-min(x for x,y in rot):
        n*=2
    t,v=F(n*n-1,n*n+1),F(2*n,n*n+1)
    return [((x+t)/(1+t*x),v*y/(1+t*x)) for x,y in rot]


def chord(P,Q):
    px,py=P;qx,qy=Q
    kx,ky=py-qy,qx-px
    k0=kx*px+ky*py
    return k0,kx,ky


def triple_disk(points):
    points=boost(points)
    at=sorted(set(p for p in points if squared(p)==1),key=lambda p:p[1])
    body=[p for p in points if squared(p)<1]
    old=set((m*x,y) for x,y in points for m in (1,-1))
    k0,kx,ky=chord(*at[:2])
    L=lambda p:kx*p[0]+ky*p[1]-k0
    assert all(L(p)*L(at[2])>0 for p in at[2:])
    d=1 if L(at[2])<0 else -1
    n=4
    while True:
        b_s=-kx+F(d,n)
        den=b_s*b_s+ky*ky-k0*k0
        n*=2
        if den<=0:continue
        alpha=(b_s+kx)/den
        a,b,c=alpha*k0,alpha*b_s,alpha*ky
        if min(1+2*x*a for x,y in points)<=0:continue
        third=[((-x+2*x*b)/(1+2*x*a),(y+2*x*c)/(1+2*x*a)) for x,y in points]
        touched=set(p for p in third if squared(p)==1)
        if len(touched-old)!=2 or any(squared(p)>1 for p in third):continue
        return list(old)+third


def outside_19(c=-100):
    X=[(F(1,2),-F(1,2),F(0)),(F(5,8),-F(1,2),F(3,8)),(F(5,6),-F(1,2),F(2,3))]
    r=F(c+3,c*c-8)
    Ts=[(F(0),F(0),F(0)),(F(0),F(1),F(0)),(3*r,c*r,r)]
    assert r<0 and all(h+F(1,4)>0 for h,x,y in Ts)
    pts=[]
    for h,x,y in Ts:
        for h0,x0,y0 in X:
            z,w=(y+y0)/(h+h0),-(x+x0)/(h+h0)  # clockwise rotation
            pts.append(((z+F(3,5))/(1+F(3,5)*z),F(4,5)*w/(1+F(3,5)*z)))
    at=pts[:-1];g=pts[-1]
    assert all(x>0 for x,y in pts)
    assert len(set(at))==8 and all(squared(p)==1 for p in at)
    assert squared(g)>1
    k0,kx,ky=chord(*pts[:2])
    L=lambda p:kx*p[0]+ky*p[1]-k0
    alpha=-(squared(g)-1)/(4*g[0]*L(g))
    a,c=alpha*k0,alpha*ky
    D=1-4*(c*c-a*a-alpha*kx)
    assert D>0
    assert all(1+2*x*a>0 for x,y in pts)
    # The y values of the three new contacts don't depend on which real
    # root for b is used, and distinguish all three from the old contacts.
    yy=[(y+2*x*c)/(1+2*x*a) for x,y in (at[0],at[1],g)]
    assert len(set(yy))==3 and set(yy).isdisjoint(y for x,y in at)
    return D,yy


if __name__=="__main__":
    pts=base_points()  # a rational eight-contact two-triangle base
    for k in range(2,7):
        n=len(set(p for p in pts if squared(p)==1))
        assert n==5*2**(k-1)-2 and all(squared(p)<=1 for p in pts)
        print(f"k={k}: {n} circular points, all points in disk")
        if k<6:pts=triple_disk(pts)
    D,y=outside_19()
    print("Unrestricted three-triangle example: 19 distinct fixed unit-circle images")
    print("Quadratic discriminant",D)
    print("Three new y coordinates",y)
```

### verify_circle_doubling.py

```python
"""Exact rational arithmetic for the exhibited 8•2**s circle contacts.

The proof that the high-dimensional lift has the asserted face lattice is in
CAYLEY_BACHARACH_DEFORMED_PRODUCTS_ZH.md, not a conclusion of this script.
"""
from fractions import Fraction as F


def squared(p):
    return sum(x*x for x in p)


def base_points():
    X = [(F(1,2),-F(1,2),0), (F(5,8),-F(1,2),F(3,8)),
         (F(5,6),-F(1,2),F(2,3))]
    T = [(0,0,0), (0,1,0), (F(21,8),F(7,2),F(7,8))]
    U = [(h+F(1,4),x,y) for h,x,y in T]
    V = [(h-F(1,4),x,y) for h,x,y in X]
    p = []
    for a,x,y in U:
        for b,z,w in V:
            assert a>0 and b>0
            u,v = a/(a+b),b/(a+b)
            assert u+v==1 and u/a==v/b
            p.append((u*x/a+v*z/b,u*y/a+v*w/b))
    assert set(p[:-1]) == {(F(s),0) for s in (-1,1)} | {
        (F(s*4,5),F(3,5)) for s in (-1,1)} | {
        (F(s*3,5),F(4,5)) for s in (-1,1)} | {
        (F(24,25),F(7,25)),(F(12,13),F(5,13))}
    assert squared(p[-1])<1
    return p


def double(points):
    # Choose the excluded angle by using a rational rotation.
    for n in range(len(points)+1):
        a,b=F(1-n*n,1+n*n),F(2*n,1+n*n)
        rotated=[(a*x-b*y,b*x+a*y) for x,y in points]
        if (-1,0) not in rotated:
            break
    else:
        raise ValueError("too many forbidden directions")
    # Disk boost with a rational t and rational sqrt(1-t*t).
    bound=-min(x for x,y in rotated)
    n=2
    while F(n*n-1,n*n+1) <= bound:
        n*=2
    t,v=F(n*n-1,n*n+1),F(2*n,n*n+1)
    assert v*v+t*t==1
    out=[]
    for x,y in rotated:
        assert 1+t*x>0
        px,py=(x+t)/(1+t*x),v*y/(1+t*x)
        assert px>0 and squared((px,py))<=1
        out.extend(((px,py),(-px,py)))
    return out


if __name__ == "__main__":
    pts=base_points()
    for s in range(5):
        assert len(pts)==9*2**s
        assert len(set(p for p in pts if squared(p)==1))==8*2**s
        assert sum(squared(p)<1 for p in pts)==2**s
        print(f"s={s}: {8*2**s} distinct contacts, {2**s} interior points")
        if s<4:
            pts=double(pts)
```

### interior_arc.cpp

```cpp
#include <algorithm>
#include <iostream>
#include <vector>
#include <unordered_map>
using namespace std;
using ll=long long;
ll powm(ll a,ll n,ll p){ll x=1;while(n){if(n&1)x=x*a%p;a=a*a%p;n>>=1;}return x;}
bool prime(int p){for(int k=2;k*k<=p;k++)if(p%k==0)return false;return p>=2;}
vector<int> pf(int n){vector<int>(0);vector<int>o;for(int k=2;k*k<=n;k++)if(n%k==0){o.push_back(k);while(n%k==0)n/=k;}if(n>1)o.push_back(n);return o;}
int main(){
 for(int n:{12,18,24,30,36,42,48,60,72,84,90,96,120,168,180,210,240,420}){
  int p=1000000/n*n+1;while(!prime(p))p+=n;
  ll t;auto f=pf(n);for(int a=2;;a++){t=powm(a,(p-1)/n,p);bool ok=true;for(int k:f)if(powm(t,n/k,p)==1)ok=false;if(ok)break;}
  vector<ll> z(n,1);for(int i=1;i<n;i++)z[i]=z[i-1]*t%p;
  vector<int> iv(p);iv[1]=1;for(int i=2;i<p;i++)iv[i]=p-(ll)(p/i)*iv[p%i]%p;
  for(int b=4;b<=n/2-3;b++){
   unordered_map<int,vector<pair<int,int>>> groups;
   for(int i=1;i<b;i++)for(int j=b+1;j<=n/2;j++){
    int q=(z[(i+j)%n]-z[b]+p)%p;
    if(!q)continue;
    int s=(z[i]+z[j]-1-z[b]+p)%p;
    int k=(ll)s*iv[q]%p;
    groups[k].push_back({i,j});
   }
   for(auto& [key,g]:groups)for(int i=0;i<(int)g.size();i++)for(int j=i+1;j<(int)g.size();j++)if(g[i].first<g[j].first&&g[i].second<g[j].second)
    for(int k=j+1;k<(int)g.size();k++)if(g[j].first<g[k].first&&g[j].second<g[k].second)
     cout<<n<<" "<<b<<" "<<g[i].first<<" "<<g[i].second<<" "<<g[j].first<<" "<<g[j].second<<" "<<g[k].first<<" "<<g[k].second<<"\n";
  }
 }
}
```

### verify_interior_arc.py

```python
from fractions import Fraction
from pathlib import Path
from sympy import Poly,cyclotomic_poly,symbols
z=symbols('z')
best=None; ws=[]; cnt=0
for line in Path(__file__).with_name('interior_arc_candidates.txt').read_text().splitlines():
 n,*v=map(int,line.split()); mod=Poly(cyclotomic_poly(n,z),z)
 v=[0,*v]
 pairs=list(zip(v[::2],v[1::2]))
 q=[z**((a+b)%n) for a,b in pairs]
 s=[z**a+z**b for a,b in pairs]
 if any(not Poly((s[j]-s[0])*(q[1]-q[0])-(s[1]-s[0])*(q[j]-q[0]),z).rem(mod).is_zero for j in (2,3)):continue
 cnt+=1
 arc=Fraction(max(v),n)
 if best is None or arc<best:
  best=arc;ws=[(n,pairs)]
 elif arc==best:ws.append((n,pairs))
print('Verified',cnt,'successes; minimum',best,'witnesses',ws)
```
