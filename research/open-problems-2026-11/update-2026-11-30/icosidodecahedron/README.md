# 截半二十面体：联合加法容量与残差结构

真实松弛矩阵尺寸 32×30，研究目标是排除 11 项非负分解或给出精确构造。**原题仍是 11 或 12。**

- [至少 10 个真正失衡分量](native/ico_astra/after_resume/NATIVE_GLOBAL_AT_LEAST_TEN.md) · [10 个失衡、残差秩 2 完全闭合](native/ico_astra/after_resume/NATIVE_TEN_RANK_TWO_FULL_CLOSURE.md)
- [10 个失衡、残差秩 3：恰三个失败方向完全闭合](native/ico_astra/after_resume/NATIVE_T10_THREE_DIRECTIONS_LOCAL_HALL.md)
- [共同运输的 Hall 容量与配对消元](native/ico_astra/after_resume/NATIVE_TRANSPORT_HALL_SPARSIFICATION.md) · [同一方向的原始列最多五个](native/ico_astra/after_resume/NATIVE_T10_FAILURE_DIRECTION_MAX_FIVE.md)
- [11 个全部失衡、残差秩 2 的左秩 7 子支完全闭合](native/ico_astra/after_resume/NATIVE_T11_RANK2_LEFT7_CLOSURE.md)
- [3×3 联合容量的精确九列构造，及饱和网格不能与小组联动的证明](native/ico_astra/after_resume/NATIVE_T11_GRID33_SATURATION_AND_FAILURE_CHARTS.md)
- [最新核验截点：余 24 个角序轮廓](native/ico_astra/after_resume/NATIVE_T11_RANK2_TWENTY_FOUR_CUTOFF.md)。这 24 个是条件轮廓而非 24 个分解。额外的 8+4 精确枝附作首核；7+4 搜索保留为探索。

工作副本由本续档的 `restore.py icosidodecahedron --out …` 生成。后续程序依赖 [前一档真实松弛输入](../../ico/replay/ico_astra)。设置 `ICO_BASE` 指向该绝对目录；若从仓库根运行，使用：
```sh
export ICO_BASE="$(realpath research/open-problems-2026-11/ico/replay/ico_astra)"
python3 research/open-problems-2026-11/update-2026-11-30/restore.py icosidodecahedron --out /tmp/ico-replay
cd /tmp/ico-replay
python3 ico_astra/after_resume/verify_t11_grid33_exact_nine.py --pure
bash ico_astra/after_resume/replay_t11_rank2_24_cutoff.sh
```
