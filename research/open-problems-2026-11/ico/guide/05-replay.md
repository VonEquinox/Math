# 复现与审计：从实际坐标开始

**运行前提。** Python 3，NumPy、SciPy、SymPy、threadpoolctl；C++17/20 编译器。SAT 分支另外使用 CaDiCaL，研究时版本 3.1.0，提交 `e4d9bd93af444c6575a908a24da2c4130cb2a1c7`，以及相应 DRAT/LRAT 检查器。先按需从 [CaDiCaL 官方源码](https://github.com/arminbiere/cadical) 编译，不把编译缓存当作数学成果。早期脚本使用固定 `/tmp` 临时名；在独立临时环境运行，避免并行覆盖。核心字段是一对整数／有理数，表示 a+bφ。

在本归档的 `replay/ico_astra/` 下，先运行 `bash ../../guide/prepare-core.sh` 编译小型 DD 程序、装入共享原生输入。再按需选择：

| 核验 | 脚本、输入、已存记录 |
|---|---|
| 30 个实际点、32 个实际面与12项上界 | [精确原始输入](../replay/ico_mining/ico_exact.json)、[从十二极点坐标重建](../replay/ico_mining/construct_ico.py)、[标准12项全部960格及360个高度关系](../replay/ico_astra/verify_native_universal_balanced_upper12.py)。 |
| 全平衡唯一性，真实局部4/5/7列构造 | [4095原射线支撑](../replay/ico_astra/verify_native_zero_twelve_unique.py)、[物理构造重验](../replay/ico_astra/verify_native_balance_sharp_families.py)、[峰值物理核验记录](../replay/ico_astra/nativeGraph/globalBalanceExactSharp.log)。 |
| 任一原生节点全部校准时恰十二 | [总入口](../replay/ico_astra/verify_native_k5_exact12.py)、[24×30真构造](../replay/ico_astra/nativeGraph/K5fullX5_exact12.json)、[终端证据](../replay/ico_astra/nativeGraph/true21AllThird.log)。完整入口会先重建秩分支、再执行独立搜索。 |
| 全局 t≥9 与29列 | [八失衡排除主核](../replay/ico_astra/verify_native_global_nine_uncalibrated.py)、[反序独立重建](../replay/ico_astra/verify_native_global_nine_uncalibrated_cold.py)、[16个终端物理方向及四象限校验](../replay/ico_astra/verify_original_balanced20.py)。 |
| 17点四维极值及其自身 xc=12 | [字面几何见证](../replay/ico_astra/original_17_vertices_witness.json)、[逐格确切12项](../replay/ico_astra/original17_exact_xc12_nmf.json)、[参考验算](../replay/ico_astra/verify_original17_xc12.py)；深入下界需要两个大 DRAT，逐件 SHA-256 见清单，不能把只跑上界等同完整下界。 |
| 7166 掩码：各列可行不等于全局可行 | [逐列可达校验](../replay/ico_astra/prove_optimal_marginals_fail.py)、[跨列联合校验](../replay/ico_astra/verify_true_multicolumn.py)。 |
| H₃／H₄ 差体反例 | [H₃ 重建与支撑函数检验](../replay/ico_astra/audit_minkowski_from_icosahedron.py)、[H₄ 精确壁空间和奇函数](../replay/ico_astra/audit_h4_wall_exact_root.py)。 |

**文件去留。** `manifests/published-tree-*.tsv` 给出本整理版的每个文件名、字节和 SHA-256（不递归列自身）。`original-proof-objects-*.tsv` 是原始压缩证明对象的逐件尺寸和 SHA-256，列入清单不等于已经上传它的原始字节。`original-families-*.tsv` 给出历史运行数据族规模。小型不可读的证书在 `proof-objects/` 按**单一有名证书**以 Base64 存储；先解码回其原始文件方能调用校验器，不把多个证明压成一个包。较大的完整原始 DRAT 和可重建的海量展开表没有伪装成小文件；请按 [已知缺项](06-record-gaps.md) 的说明区分“完整重验”、“检查已留存的证明摘要”和“需重新生成”。

**冻结要求。** 本次仅归档既有结果；读取日志不是进行新证明。运行搜寻程序是读者显式发起的复现实验，归档本身没有后台排程。
