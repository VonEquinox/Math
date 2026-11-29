# 极大截集的权和六维几何覆盖

## 核心成果和阅读顺序（2026-11-28 22:32 更新）

- **[论文 Question 12：极大平面次大权的短证明](SHORT_PROOF_ZH.md)**，附 [英文 5 页 PDF（可编辑排版源）](../manuscripts/boolean_hyperplane_stability.tex) / [可编辑 LaTeX](../manuscripts/boolean_hyperplane_stability.tex)；以及更强的任意实系数尖锐稳定性 [循环证明](SHARP_LINEAR_CYCLE_ZH.md)。
- **[论文 Question 13：任意实系数、无极大性假设的完整近单位权充要判据](QUESTION13_COMPLETE_ZH.md)**。只需计异常项、计单位项，再计算普通负步的一项截顶和。英文 [6 页完整推导 PDF（可编辑排版源）](../manuscripts/complete_near_unit.tex) / [可编辑 LaTeX](../manuscripts/complete_near_unit.tex)；[独立有限审计](../programs/02-near-unit-stability-01.md#item-9f3723e5f1ca)。
- **[整数缺口的每标记精确可加分解、多跳可加更新极限](02-near-unit-stability-01.md#item-3795495d834c)**：总和二圆字只有一或二道绝对严格上纪录，并非把同一事件错误相加。本短证还显著简化 Q13 任意多个整数大跳的充分性。
- [唯一大正整数的无相消森林计数及截顶判据](02-near-unit-stability-01.md#item-c36465bd4836)、[单标记更新极限](02-near-unit-stability-01.md#item-2875cd3b1cc0)、[带标记正步的尖锐符号容量](03-joint-capacities-01.md#item-c77587808350)。
- 原始文献与正式问题：[Das、Djaljapayan、Lin 和 Yu，EJC 33(4), P4.37](https://doi.org/10.37236/12528)，[Clifton 和 Huang 原始权方法](https://arxiv.org/abs/1904.12885)。本目录是未发表研究手稿及可重放审计，不等于已正式发表或已完成外部同行评议。

### 从正式问题分出的独立工具：原始结论、推论和验证分开阅读

- **正式 Questions 14–15 的全维大重数解**：[整数格与半群证明](QUESTION14_15_ZH.md)、[余类的准确维数与指数密度](04-cover-lattice-01.md#item-1e3082d6d378)、[英文手稿 PDF（可编辑排版源）](../manuscripts/eventual_hypercube_covers.tex)。小维[最低分数最优均匀周期构造](05-finite-covers-01.md#item-ee3605f5e26d)不是最少普通均匀覆盖重数。
- **布尔几何工具，非论文中的同编号猜想**：[遗漏所有原生单点的半权锐界及三种全部等号](03-joint-capacities-01.md#item-8c1d0cd0fcbf)，[三页英文自含证明（可编辑排版源）](../manuscripts/no_singleton_half_mass.tex)。[正负两个有限标签容量及各自完整等号](08-polynomial-grid-01.md#item-9fc846fbfa14)。
- 单位面之间[共同割的 Prüfer 概率、所有阶相容概率与齐次联合下界](PRUFER_JOINT_CAPACITY_ZH.md)；[双行多块完整谱端及取等](03-joint-capacities-01.md#item-b34def2ed923)，[英文证明（可编辑排版源）](../manuscripts/joint_cyclic_partitions.tex)。
- [指定 k 维实子空间的森林首、次容量](FOREST_SUBSPACE_CAPACITY_ZH.md)；[指定 q 张布尔单位面](03-joint-capacities-01.md#item-3366eb50331f)与[任意块数](03-joint-capacities-01.md#item-75ea3a3b8d71)的第一、严格第二共同权全参数公式，[四页英文 PDF（可编辑排版源）](../manuscripts/forest_subspace_capacity.tex)。这是给定面数时的最大/次大共同权，**不是所有这些平面必有公共顶点**。
- [精确计数复杂性及参数算法](02-near-unit-stability-01.md#item-5fe045ce70c8)：两个输入行、多块的精确加权计数已具强 #P 完全性（多项式时间 Turing 归约），给出分块数、活跃桩数受限的精确算法。
- 独立核验：原生六维462单位面、175030交痕、739359个可达(交痕,q)逐一通过 [C++](../programs/03-joint-capacities-01.md#item-ffb97bcc22f0)；其他分块数至七个标签 [Python](../programs/03-joint-capacities-01.md#item-eeee4308dede)；半权等号的445528个原始点权测试 [Python](../programs/10-general-tools-02.md#item-3c70def8ebec)。

### 较早推导、严格子结果及计算证书


1. [Question 12 短证明](SHORT_PROOF_ZH.md)：增广坐标对称性、一般缺口，第二、第三、第四大权。
2. [不用增广重标号的另一证明](QUESTION12_ZH.md)：直接在有标签圆排列中插入唯一大跳步，分类第二大权的全部等号。
3. [首达权递推与第四档全分类](01-sharp-weight-01.md#item-ee070c47f3fe)：任意唯一大项的精确递推和严格单调性，以及靠近顶权窗口的全参数化、第五与第六档通式；[直接核验](../programs/01-sharp-weight-01.md#item-fcea5dc5ba6b)。
4. [六维 22 重覆盖需 55 张](10-general-tools-01.md#item-487fac6dde7c)、[42+20m 重覆盖需 103+49m 张](10-general-tools-01.md#item-e5302f047500)、[13 重覆盖需 33 张](10-general-tools-01.md#item-3a58f2b0404a)。均以整数证书而非优化器超时完成。K=22/42 的原问题直接见 [EJC P4.37 的 Theorem 5 和 §4.1](https://doi.org/10.37236/12528)。K=13 是六维函数的额外实例。
5. [六维所有极大轨道证书](../evidence/orbits_n6-csv-01.jsonl#L1)：1052个坐标置换轨道、223559个有标签避原点平面，两种不同的完备枚举逐项一致。历史上不应视六维立方体顶点超平面的枚举为首创。
6. [七维全谱](../evidence/seven_histogram-csv-01.jsonl#L1)：总计 66549475 个有标签避原点极大平面，在七坐标置换下为 31059 轨。规范化系数有非整数时，七维最大权是 3528/5040=7/10。运行 [seven_orbits.cpp](../programs/05-finite-covers-01.md#item-776a75c64243)；其 Cramer 分子上界 9 由 [basis_crosscheck.cpp](../programs/10-general-tools-01.md#item-e4acfd6645ac) 在全部六维二元行基上验证。行列式分母\(\le32\) 来自 \(8^4/2^7\) 的 Hadamard 上界；Cramer 分子含全 1 列，用任意基准行减另外各行并每列酌情反号，所得六阶二元行列式绝对值即其分子。七阶满秩也可模 127 审计，因为最大行列式不超过32。

整个文件夹是内部复核过的研究材料，不代表完成外部同行评议或原创性查全。检验方法及证明依赖见各文档。

7. [四个分数增广系数的半整数刚性](08-polynomial-grid-01.md#item-38c180d56a60)：四个必全为半整数；其余系数全为1时最大权闭式及任意维的近单位权例族。

### 新增：非整数分支完全尖锐、以及可用于覆盖的收缩工具
- [全维最重非整数平面：三步独立短证及等号分类](01-sharp-weight-01.md#item-715a1e9b2754)，本目录最优先阅读。只用两标签收缩递推、五点相交边族与四个半整数的显式优化。没有使用此前论文的 Claim 9。
- [含额外六/七分数交叉论证的长证](01-sharp-weight-01.md#item-e8cecc718d0d)、[四半整数基型计算](08-polynomial-grid-01.md#item-38c180d56a60)、[精确有理复算](../programs/01-sharp-weight-01.md#item-d71b54b005ac)。
- [单位权覆盖的二标签收缩容量与六维奇偶图约束](03-joint-capacities-01.md#item-3cd10daa6559)。
- [分数权的第二大值、整个顶端带与三平方定理](01-sharp-weight-01.md#item-e309ceef14ab)。
- [Theorem 8 后的大维稳定性：充分大维数时只有 O(r) 个分数，较强“少于 r”建议的反例](02-near-unit-stability-01.md#item-6e316731c249)。
  该文§5利用相邻前缀不能同时整和，将大维线性系数进一步降至约 1.732265。
- [所有维数的线性稳定性：4n(1−w) 个非整数上界](02-near-unit-stability-01.md#item-dcd1c2b11a23)，以完全自含的双梯字分解回答原文 Theorem 8 后的 O(r) 期待；[230603个有标号排列复验](../programs/03-joint-capacities-01.md#item-436fa3576718)。
  利用全维双梯界与精确超几何峰值，该文§7最终把1.732265的适用范围放宽到 n≥Cδr（常数依赖精度）。
- [平行超平面多层调和容量、全部等号与加法子群稳定性](03-joint-capacities-01.md#item-2ce617cb6a58)。
- [六维15重覆盖恰需38张：证明、范围与无求解器重放](10-general-tools-01.md#item-05bf565b5353)。
- [英文五页工作稿（PDF）（可编辑排版源）](../manuscripts/boolean_hyperplane_stability.tex) / [LaTeX 源文件](../manuscripts/boolean_hyperplane_stability.tex)：问题12、全维线性稳定性、分数尖锐谱及平行切片容量放在同一证明链中。未发表。
- [首次返回子群的 1/q 容量：所有可见系数非整数时最大权恰 1/2，含等号全分类](03-joint-capacities-01.md#item-f2dd13be3de1)；同法处理平行多层。
- [多层预算的统一加权版](03-joint-capacities-01.md#item-588c55c7dc99)，显式注明有限高度集、加法子群与固定维数截断。
- [六维十重覆盖的真实进展（尚未定值）](10-general-tools-01.md#item-570058441e43)：25面中两张非单位不可能，单非单位的多种谱型也已经排除。
- [全维最佳系数2：随机同余配组、二进有理及没有奇扭的系数群](10-general-tools-01.md#item-4b6140687868)。任意异奇分母仍未覆盖。

* [全维最多12个增广分数标签的最优常数2](10-general-tools-01.md#item-8bd9dc279aed)。

* **[任意实系数的最优线性稳定界、全部等号及逐标签模容量](SHARP_LINEAR_CYCLE_ZH.md)**：主证是循环旋转计数，无数值或枚举依赖，覆盖前列所有分母分支。

* **[多高度、逐标签群证据的循环纪录恒等式与有限抽样容量](03-joint-capacities-01.md#item-257362fede11)**。

* **[低整数和超图的分数顶点覆盖联合容量](03-joint-capacities-01.md#item-050c6e3aeab6)**：有向圈、原始对偶证书、任意倍数的算术界及严格分离星图。

* **[尖锐单标签稳定性与全部 p≥2 等号](03-joint-capacities-01.md#item-ce4afe6723fd)**：若非单位权，增广命中 $p$ 个单标签，则 $w\le\max(1/2,p/(p+1))$。近单位所有实迹必须有 $p\ge n/r-1$ 个顶层点。[逐排列与目录校验](../programs/03-joint-capacities-01.md#item-880c5b8786df)。
* **[Q13 含分数全部分支的无负尾限制判据](02-near-unit-stability-01.md#item-f11a264b7e5b)**及[显式阈值算法与有限人口生日碰撞界](02-near-unit-stability-01.md#item-600aae97b9d7)；[所有近单位实迹的线性正规高度、输出阶和仿射纤维](02-near-unit-stability-01.md#item-be777fefb2cd)。
* **[低维实仿射点秩容量与拟阵多价联合不等式](10-general-tools-01.md#item-9f0712bdf458)**；[前两档权与全部等号](10-general-tools-01.md#item-cc21a9ff9c80)，[第三档、缺两个单位点的锐屏障](10-general-tools-01.md#item-b17c645e0a99)。
* [固定残秩的完整轨道和谱参数核](01-sharp-weight-01.md#item-2b06812d2d27)，附[可执行权、轨道与标号化计数](../programs/01-sharp-weight-01.md#item-ec395093ee0c)、[原始秩格全量独立校验](../evidence/verification_logs-02.jsonl#L182)。[固定单位点数量与行秩，大维的整层精确最大权](10-general-tools-01.md#item-37bcf9e21651)，[有限层精确对照](../evidence/verification_logs-02.jsonl#L57)。

* [多个不交等和块的精确循环联合容量、全体单位等号及全分数的锐指数抑制](03-joint-capacities-01.md#item-46dd12728df9)：这是布尔子集和问题，不是 NMF 的私有路径容量。[标记恒等式、末步递推和完整圆字的独立测试](../programs/02-near-unit-stability-01.md#item-1202612c71ac)。
* [Q13 非渐近有效常数](02-near-unit-stability-01.md#item-9cbae887126e)：若 $n(1-w)\le R$，截顶分母可统一取 $O((R+1)^{14})$、必要的相对余量至少 $c(R+1)^{-7}$；反向任何有效截顶证书都有可计算的真实缺口上界，不需要子列或遍历立方体。

* **[线性巨负核与单指数近权精确算法](02-near-unit-stability-01.md#item-49796d81b23f)**：在全部实系数上有巨负数至多 $4r$，总例外核至多 $6r$；二进有理输入可在 $2^{O(r+1)}\operatorname{poly}(n,L)$ 精确判定 $n(1-w)\le r$。

* [单指数量级的条件下界、一般阈值的 PP 完全性与计数保持归约](01-sharp-weight-01.md#item-2b1128579cec)：全正有理输入追加许多单位，权的微小差恰好编码满足赋值数。[原始公式与阈值复验](../programs/01-sharp-weight-01.md#item-676f630e5661)。

* **[计算复杂性的尖锐分界与零返回核](02-near-unit-stability-01.md#item-87581a37ca1f)**：至多一个整数大正时全维精确多项式；两个完全相等的大正已 PP 完全。在没有大正整数时，至多三个非整数容易，恰好四个半整数已足够难。程序 [zero_return_kernel.py](../programs/01-sharp-weight-01.md#item-d5644e7c4119) 还支持实二次域等已知线性无关基的精确系数。

* [真正全正、满秩极大面的 #P 图灵归约和稀疏 ETH 下界](01-sharp-weight-01.md#item-9c9945be78c3)：实际生成 $Xc=1$ 的可逆 0/1 锚定矩阵、用单位填充提取目标基数层。[可运行构造器](../programs/01-sharp-weight-01.md#item-261f31b8a5d7)。
* [实际满秩例的全部正系数、分母与 0/1 锚矩阵](../evidence/objects-01-sharp-weight-01.jsonl#L1)：原式 $(x_1\lor x_2)\land(\neg x_1\lor x_3)$ 恰4个满足赋值。
* [同时保留单一负整数、幺模极大性、权趋1及单指数条件障碍的双变量矩插值](02-near-unit-stability-01.md#item-9c3f3a129d55)；这是较强的新研究稿，需与几何校准和矩方程分别独立审读。

### 全维固定维数的最终覆盖定理

[原论文 Q14/Q15 及精确最终公式](QUESTION14_15_ZH.md)：一星列整数格的唯一同余障碍，混合进位与单一数值半群判定最终精确值，通用上限为调和下界加一。

[哪些维数无终局缺口、以及坏余类精确熵密度](04-cover-lattice-01.md#item-1e3082d6d378)：七个例外维数；整列指数是 1−h(1/3)，不只是一条特选子列。

[完整英文论文稿（PDF）（可编辑排版源）](../manuscripts/eventual_hypercube_covers.tex) · [LaTeX 源码](../manuscripts/eventual_hypercube_covers.tex)。

[七八维最小LP均匀周期与对称障碍](05-finite-covers-01.md#item-ee3605f5e26d)：七维7种嵌入；八维仅需7个非二元轨道代表，纯整数重建。

[首达凸包、最小命中支撑与真实末标签](03-joint-capacities-01.md#item-60e54dbeeab1) · [运输树判准、全部等号、多约束及多块容量](03-joint-capacities-01.md#item-d297d6c914f2)。

[英文首达凸包论文稿（可编辑排版源）](../manuscripts/first_hit_polytope.tex) · [LaTeX](../manuscripts/first_hit_polytope.tex)。

[只由布尔命中表重建首达证书](03-joint-capacities-01.md#item-dfe33bbdf27a) · [反链截迹的严格次档；加极大性后的大维精确分类](10-general-tools-01.md#item-a2ea253134be)。

[最稀疏命中 1/d 的所有显式系数等号（任意 d，一共三类）](03-joint-capacities-01.md#item-d838ffdbaa90)。

- [上理想禁低层分数覆盖：唯一逐点对偶、最高三层整数闭式](04-cover-lattice-01.md#item-07515f57ab36)；[一般截断层的一星整数格、全部大重数二择一公式](04-cover-lattice-01.md#item-4b6e1c8d700d)。

- [三维穿孔立方的符号幂：九次五重、四节点Cayley三次与全部上理想的线性模型分离](08-polynomial-grid-01.md#item-7896d33229f1)。

- [七个立方体顶点：非均匀多项式、超平面与唯一整数障碍的完整二参数公式](08-polynomial-grid-01.md#item-2800d246e600)。

### 受保护的网格多项式、四维计算和新联合容量
- [三维带权精确式](08-polynomial-grid-01.md#item-2800d246e600)、[固定维高重数严格界](08-polynomial-grid-01.md#item-311998ef2c06)、[四维前40个精确值、含两份不同生成器](08-polynomial-grid-01.md#item-688e9ed99b2b)。
- 四维两条共享锥线的[双向首个非零 jet 容量](08-polynomial-grid-01.md#item-c88428f81d7f)给出 $27/14\le\lambda_4\le39/20$；[锐界空间的四面体半群](08-polynomial-grid-01.md#item-7061f61e776e)、[早期逐锥推导](08-polynomial-grid-01.md#item-c40fedca36be)。
- 任意布尔维数的多重数 Schwartz–Zippel [完整等号分类](08-polynomial-grid-01.md#item-be91d4094620)、[首个严格缺口恰为平均重数1/8](08-polynomial-grid-01.md#item-4b20a06b3689)、[三维全部首亏不可约面的三角次数表](08-polynomial-grid-01.md#item-d9f534abbb7b)。

**四维新审计。** [两有向点与对角导数](08-polynomial-grid-01.md#item-765b305414f8)独立证 $14p_4(k)>27k$（不把严格点态推出极限严格）；[第三门槛证书](08-polynomial-grid-01.md#item-61767e0503f6)已得40至59重精确，且60重恰为117。

[混合单/双割整数奇偶强化](08-polynomial-grid-01.md#item-321e6f002023)，[一张异号片上的所有饱和迹和对称延拓](08-polynomial-grid-01.md#item-1c8734ae197a)。

[四个五标号白点不变量及10秒短有理证书](05-finite-covers-01.md#item-9caabe16a523)；[任意固定维、无搜索显式节省时刻](08-polynomial-grid-01.md#item-8b456c6476ea)。

[第四门槛区间：60至69重已逐级确定](08-polynomial-grid-01.md#item-303feff839e6)。
