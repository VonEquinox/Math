# 布尔立方体超平面的尖锐权重、联合容量与覆盖

这条线起于一个已提出的问题：**若避开原点的超平面截出的布尔点集按包含关系极大，它最大的非单位权重究竟是多少？** 本库内的证明稿给出 $1-1/(n-1)$ 的上界，并分类等号。另有关于近单位权、大重数覆盖、评价多项式的独立研究。这里“已证”指有完整数学推导或可逐点/逐分支重放的计算证据；不指已经外部同行评审或确认历史优先权。

## 先读这四个结果

| 原问题 | 本档案结论 | 直接阅读 |
|---|---|---|
| Das、Djaljapayan、Lin、Yu, Question 12 | 对所有 $n\ge2$，极大迹的权重若非1，则不超过 $1-1/(n-1)$；$n\ge4$ 有三族等号。无需数值枚举完成一般证明。 | [完整证明与原文出处](derivations/QUESTION12_ZH.md) · [短证明](derivations/SHORT_PROOF_ZH.md) |
| 同文 Question 13 | 对任意实系数、无需极大，给出序列满足 $w=1-O(1/n)$ 的系数充要条件。分单位整数、含非整数、非单位纯整数三支。不是每个固定 $n$ 的近权表。 | [精确定义与双向证明](derivations/QUESTION13_COMPLETE_ZH.md) |
| 同文 Questions 14–15 | 对每个**固定** $n$，当 $k$ 充分大时，$\lceil kH_n\rceil\le f(n,k)\le\lceil kH_n\rceil+1$，并有最终精确的半群判据。原文采用上取整；不把这个上界套到任意小 $k$。 | [整格、饱和及锐性](derivations/QUESTION14_15_ZH.md) |
| 七维七重覆盖的有限实例 | 已给出七维 $f(7,5)=15$、$f(7,6)=17$、$f(7,8)=22$。**$f(7,7)$ 仍是19或20**；假如19可行，它的真切图目前仅余57类，而非找到了57个真解。 | [五重](derivations/SEVEN_SMALL_FIVE_ZH.md) · [六重](derivations/SEVEN_SIX_EXACT_ZH.md) · [八重](derivations/SEVEN_EIGHT_EXACT_ZH.md) · [七重账本](STATUS_7D.md) |

原始文献：[Stability for Hyperplane Covers](https://doi.org/10.37236/12528)。设 $S$ 对应非零布尔点，权 $w_S=1/(|S|\binom n{|S|})$；平面权是其命中点权之和。$f(n,k)$ 是每个非零点至少覆盖 $k$ 次所需的最少真实仿射超平面张数，可重复且均不能过原点。加权问题、线性因子覆盖问题、任意多项式多重消失问题是三件不同的事。

## 哪些方法可迁移？

* **循环记录与首达。** 把点权和改写为随机标签排列的首达事件，通过严格/弱记录分解约束异常整数和非整数系数。[任意实系数的尖锐线性界](derivations/SHARP_LINEAR_CYCLE_ZH.md)
* **共同容量而非逐事件比较。** 固定度 Prüfer 树同时记录关联割；共同概率依赖整个位于树上的割族。[共同树割](derivations/PRUFER_JOINT_CAPACITY_ZH.md) · [森林及子空间](derivations/FOREST_SUBSPACE_CAPACITY_ZH.md)。这是覆盖/树概率工具，不把它称作非负矩阵分解的同一个不等式。
* **模整流给私有核心。** 围长大于 $2r$ 时，若 $r$ 次内能把一个分数法向的所有聚合系数化为整数，则所有可行折叠共享一个唯一必需边集。阈值有偶圈极大实面锐例；清掉分数仅是成为真切的必要条件。[证明与锐例](derivations/SPARSE_RESIDUE_FOLD_CORE_ZH.md) · [固定行最多能服务多少种双折](derivations/SILENT_TWOFOLD_CAPACITY_ZH.md)
* **重数与删点。** 实平面显式 $7\times7$ 不等距网格给 Guardo–Van Tuyl 一条猜想的反例；不要将反例扩大到一般位置的所有曲线构造。[反例的精确定义与整系数验证](derivations/GUARDO_VAN_TUYL_COUNTEREXAMPLE_ZH.md)。另如四维十五点多项式重根，$60\le k\le78$ 的最小次数是 $2k-3$，而实数79重仍未定；有限域结果不能转移成实数存在。[完整边界](derivations/FOUR_78_DESCENT_ZH.md)

## 技术目录与重放

[全部专题及筛选方法](INDEX.md) · [未解决项、假设和失败路线](LIMITS.md) · [可复现操作与跨线依赖](REPRODUCE.md) · [原文件名→可读位置](metadata/SOURCE_MAP.tsv)。

为了让证书可读而非交一个压缩包，中文主证明直接展示；相关推导分成有锚点的小卷。程序按专题保存为原样可提取的源码，数值证书按可读 JSONL 分片，表格的一个记录就是一个原文件、对象子树或行块。25篇较完整手稿保留可编辑 [LaTeX](manuscripts/)，排版PDF可本地生成。没有交付编译产物、缓存、私聊记录或运行环境凭证。
