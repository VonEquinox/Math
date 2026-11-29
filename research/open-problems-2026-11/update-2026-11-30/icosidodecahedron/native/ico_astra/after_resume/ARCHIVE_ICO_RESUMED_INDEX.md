# 截半二十面体：续作归档导览

原总问题：11项非负松弛分解是否存在？**仍不知道，扩展复杂度仍为 11 或 12。** 本目录只整理原公布资料以后的证书及迭代，未修改原公布档。各小节均把完整排除、条件排除、探索严格分开。

## 建议优先阅读

1. [任何十一项至少十真失衡](NATIVE_GLOBAL_AT_LEAST_TEN.md)：所有30列各真正使用至少两个失衡槽；九真失衡全部排除。
2. [十真失衡的余秩2全排](NATIVE_TEN_RANK_TWO_FULL_CLOSURE.md)：逐角序、全实物理斜率、实际系数锥，不把某一路图或普通秩误作非负秩。
3. [十真失衡、余秩3恰三真方向全排](NATIVE_T10_THREE_DIRECTIONS_LOCAL_HALL.md)：仍可能有≥4真方向；[局部稠密核定理](NATIVE_T10_THREE_DENSE_KERNELS.md)、[相同运输边集的全真列 Hall](NATIVE_TRANSPORT_HALL_SPARSIFICATION.md) 可独立迁移。
4. [十一真失衡、余秩2且左秩7全排](NATIVE_T11_RANK2_LEFT7_CLOSURE.md)：该余秩的其余候选左秩8。
5. [可加格饱和刚性与准确达九构造](NATIVE_T11_GRID33_SATURATION_AND_FAILURE_CHARTS.md)：不依赖本题的段落为“真实极列锥中 3×3 供九必全部直接”，然后在本原矩阵给出有序域达九、精确布局唯一与共同槽校准限制。
6. [十一真失衡、余秩2缩到24项必要角序](NATIVE_T11_RANK2_TWENTY_FOUR_CUTOFF.md)：198→90→66→24，余秩2条件下最多20个正极电路；24项不是24个实际分解。当前余秩3/4与整体11未判。这一条背后的[真截面六面系数锥](NATIVE_T11_PROPER_EIGHT_FACET_CLOSURE.md)、[真八边形 Hamilton 顺序](NATIVE_T11_RANK2_PURE_8_PLUS_3_CLOSURE.md) 可独立复用。
7. [高余秩的残差线/面限制](NATIVE_T11_RESIDUAL_AXIS_AT_MOST_FOUR.md)：真轴≤4槽、三秩余平面≤6槽，未称总体排除。
8. [归档清单](ARCHIVE_ICO_RESUMED_MANIFEST.md)。

## 复算入口

从本目录用 Bash 启动脚本。请先将环境变量 ICO_BASE 指向同一 GitHub checkout 中原先公布并保留不改的 ico/replay/ico_astra 路径；相邻 ico_mining 来源也会自动加载。优先使用 Python 3.10+（依赖 NumPy、SciPy、SymPy）及 C++17 编译器。脚本生成其命名的中间表，宜在可写的干净 checkout 运行。几条老分支更耗时，复验范围都在各文稿明确写开。

    export ICO_BASE="$(realpath ../replay/ico_astra)"
    bash replay_t11_rank2_24_cutoff.sh
    bash replay_t11_rank2_24_cutoff.sh --include-8plus4-primary

上式例假设本续作目录直接位于 ico 下；若调整归档结构，相应修正 ICO_BASE。主脚本从已打印的198输入角序启步，不暗称重跑此前全部图册。完整早期分支的各自入口见清单。补充旗标只加已运行的单份精确共面8+4检查，不等于再做一次异构独立复验。

无输出空表与小的检查点可保留；很大的可重建临时表不宜直接再次提交。探索性大表、SAT 超时和浮点尝试不可归为不可行证书。
