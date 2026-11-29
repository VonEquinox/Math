# 六维超立方体：有限覆盖、整数孔与联合容量

## 主线与边界

- [三个六维有限案例的精确证明入口](astra_cube6/PROOFS_ZH.md)。有限案例给出 f(6,11)=28、f(6,31)=77、f(6,51)=125。[六维参数的扩展档](astra_cube6/ALL_K6_ZH.md)按所证范围阅读。
- 标记点版本中，32 张面要把其余非零点至少覆盖 13 次，标记点的可达最大覆盖次数仍在 5 与 8 之间。可明确排除的是若干旧分类和三元超额 9、11、13 的完整档，不能把未闭分支当成已排。19:27 冻结：1,199 个混合权候选已排；263 个纯单位权候选排了 251 个，剩 12。
- 本目录同时保存其他维数、标记点和覆盖图的有限问题；它们的上、下界必须在各自原定义下使用。非等额点目标、统一 k 重覆盖、保留单点/普通二元边际的切片是三个不同问题。

## 直接展示联合容量的例子

- [同一切片的整数 5、分数 29/2](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/H5_FRACTIONAL_INTEGRAL_SEPARATION_ZH.md)和[端点整数倍的精确半群](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/SHARP_ENDPOINT_SEMIGROUP_ZH.md)。
- [共享同一条边的分量联合取整](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/PETAL_JOINT_INTEGER_CAPACITY_ZH.md)与[不限制实法向的五维固定逐点例](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/PETAL_ALL_REAL_EXACT_ZH.md)。五维例的最少张数为 7m+(m mod 2)。
- [四维第一次放大失败、后续全部成功的例子](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/FOUR_DIMENSION_PRIMITIVE_HOLE_ZH.md)；[最低维的半正规性分界](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/SEMIGROUP_DIMENSION_THRESHOLD_ZH.md)。这里讨论真实单位面加法半群。
- [带掩码的两层整数容量](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/MASKED_RARE_JOINT_CAPACITY_ZH.md)与[任意包大小的嵌套链](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/ARBITRARY_PACKET_PRICE_CHAIN_ZH.md)。
- [奇标签临界层的素数幂模约束](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/SHARP_LAYER_PRICE_TORSION_ZH.md)及[预定奇边的加权 Turán 极值](astra_cube6/robust11/three_patterns/small_pair_table/k13_nonunit_heights/triangle_residues/PRESCRIBED_PARITY_WEIGHTED_TURAN_ZH.md)。不预定奇边时已有 Bondy–Tuza 文献结果。

## 复验与保留范围

从仓库根目录运行 `python3 research/open-problems-2026-11/cube6/astra_cube6/replay31.py`（Python 3 与 C++17 编译器）。它直接逐点检查四份 JSON 构造，然后从定义生成 11,234 个 31 重覆盖下界实例，运行两套精确排除程序，并检查四份正对照。该入口已在不使用任何缓存或额外数据的副本上重放通过。其它复验入口的保留范围见下文。

可从原始增强标号的 0/1 切向量直接代入每张面的规范系数，检查每个非零点而非仅看汇总。保留各原稿、相关源码和选定证书的目录结构。[文件清单](ARCHIVE_INVENTORY.tsv) 列出纳入文件。大量逐节点日志、构建二进制、重复数据、原始批处理的巨大中间表未上传。有的阶段需由对应生成器重建这些中间表；在确认所有外部输入和运行时间前，不把所有入口一概标成独立冷复验。任何没有达到终端的遍历仍是开放分支。
