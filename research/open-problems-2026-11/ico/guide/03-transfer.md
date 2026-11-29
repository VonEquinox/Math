# 可以迁移到其他数学问题的成果

**联合容量，不只是一个二元格测试。** 一个秩一分量的私有格沿行列交替路径会确定另一格的贡献：若路径的奇、偶边值依次给定，目标值为奇边乘积除以偶边乘积。多个分量若被迫向同一格贡献，应把它们相加再和该格实际容量比较，而不能逐个检查后放过。矩形放大只能用于必要条件，不能把放大的可能格当成真实正格。[实际矩阵的两条私有路径](../replay/ico_astra/PRIVATE_TWO_PATHS_ON_THE_ACTUAL_ICOSIDODECAHEDRON.md)、[嵌套证书](../replay/ico_astra/ORIGINAL_WIDTH11_NESTED_JOINT_CAPACITY.md)、[全松弛矩阵定量锥分离](../replay/ico_astra/FULL_SLACK_QUANTITATIVE_CONE_SEPARATION.md)。

**跨列确有严格分离。** 物理掩码 7166 中，逐列保留所有分量的共同支撑、等式与容量，分别仍有见证；但各列必须共享同一组高度时，原来的联合模型有严格矛盾。故“每一列分别可行”不蕴含“同一组分量在所有列上可行”。这只是这个掩码的严格排除，不是全局下界。[单格可达见证](../replay/ico_astra/eleven_native/7166_attained_replay.log)、[整列独立复核](../replay/ico_astra/eleven_native/7166_wholecolumn_independent_B.log)。

**从浮点恢复到真分解。** 特殊 22×30 普通秩四余矩阵具有非负秩恰10。上界恢复只是借用了浮点进入一个候选支撑，然后以私有格和逐格扣除在 Q(φ) 中解定最终因子，逐个核满660格；下界另外独立排除九项。并不是将数值误差小当作证明。[参数辨析](../replay/ico_astra/NATIVE_K5_AFFINE_PENCIL_EXACT_TEN.md)、[确切因子](../replay/ico_astra/nativeGraph/euler_K5rank4_width10_exact.json)、[独立校验器](../replay/ico_astra/verify_euler_k5_rank4_width10.py)。

**真实四维外体。** 不限该外体自身复杂度，要让一个四维多胞体的超平面截面为指定的几何正截半二十面体，最少17顶点。17点全体极值射影刚性且其自身 xc=12。有≤11顶点的更高维母体时，真正四维中间截面需至少19点；进一步要求全部原生高度平衡时需至少20点。这是三个不同的成功标准。[17点最少](../replay/ico_astra/ORIGINAL_EXACT_FOUR_DIMENSIONAL_MINIMUM_17.md)、[全部17点的刚性](../replay/ico_astra/ORIGINAL_ALL_17_VERTEX_SECTIONS_RIGID.md)、[极值自身恰12](../replay/ico_astra/ORIGINAL_SEVENTEEN_EXTREMIZER_HAS_XC_TWELVE.md)、[标准外体真实19点](../replay/ico_astra/ORIGINAL_11_OUTER_TRUE_FOURDIMENSIONAL_SECTIONS_AT_LEAST_19.md)、[全平衡20点](../replay/ico_astra/ORIGINAL_BALANCED_TWENTY_AND_NINE_FOUR.md)。

**H₃/H₄ 的非平凡 Minkowski 分解。** 两个具体反例直接针对广义 Coxeter 变形锥文献中相应基本权的不可分解性断言，与固定边长的二阶刚性无关。在 H₃ 例中显式验证 P=A−A 且 A 非中心对称。H₄ 的 3–3–5 编号 λ₃ 例独立从精确壁方程得到同样的差体构造：2640 个坐标、壁矩阵秩2631；除四维平移后变形维数为5。没有声称更一般的分类被推翻。[三维推导](../replay/ico_astra/MINKOWSKI.md)、[四维几何证明](../replay/ico_astra/H4_RECTIFICATION.md)、[独立精确壁验证](../replay/ico_astra/audit_h4_wall_exact_root.py)。
