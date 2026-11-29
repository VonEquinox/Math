# 后续源码、输入与复验材料最小清单

按同一相对目录保留下列文件。旧已发布的 ico/replay/ico_astra 及相邻 ico_mining 整树仍是依赖，不复制到续作。仅面向本题数学公开；不需要本地浏览器/账号、安装缓存、编译后的二进制、用户其他文件或完整临时表。下表脚本及数据为本续作新内容。

## A. 余秩2核心最新包（可先独立交付）

| 作用 | 源码和外部输入 |
|---|---|
| 共用真松弛行/有序域读取 | real_rays.py；现有 GitHub 旧 ico/replay/ico_astra、ico_mining |
| 准备旧198输入 | t11_rank2_after_q16_198.json（冻结，主入口从此处开始）；t10_s3_pure_coplanar_sets.py（可从物理平面再生2–5纯组）；t10_s3_pure_coplanar_sets.json（可选冻结输入，主入口会自动重建） |
| 九格严格饱和、达九和严密校准 | replay_grid33_failure_chart_reduction.sh；verify_grid33_slice_cop9.py；t11_grid33_all_native_projective.py；verify_grid33_native_rectangles.py；t11_grid33_pure_gauge_audit.py；verify_t11_grid33_exact_nine.py；verify_grid33_pure_gauge_hamming.py 与 .cpp；verify_grid33_two_small_topology.py；verify_grid33_failure_chart_reduction.py；t11_grid33_exact_nine_witness.json，t11_grid33_exact_pure_nine_witness.json |
| 八点真截面非共面六面 | replay_t11_proper_eight_facet.sh；t11_grid_8_native_geometry.py 与 .cpp；t11_grid_8_slice_type_compare.py；t11_grid_8_pure_common_axis.py 与 .cpp；t11_grid_8_pure_axes_critical.py；t11_grid_8_pure_facet_linear.py；verify_t11_grid_8_pure_facet.py |
| 八点真截面共面纯8+3 | replay_t11_rank2_pure_8plus3.sh；t11_grid_8_pure_plane.py；verify_t11_grid_8_pure_plane.py；finish_t11_rank2_pure_8plus3.py |
| (6,6)真正5+6 | t11_grid_all_direct_six_pure.py；t11_rank2_pure_56_facet.py；t11_grid_6_direct_gauge.py；verify_t11_rank2_pure_56.py |
| 混合8+2+1 | t11_grid_8_native_geometry_any.py 与 .cpp；verify_t11_grid_8_physical.py 与 .cpp；t11_rank2_mixed821_proper.py；verify_t11_rank2_mixed821.py |
| 余秩二结论和冻结数据 | replay_t11_rank2_24_cutoff.sh；finish_t11_rank2_24_cutoff.py；t11_rank2_after_calibrated_3x3_90.json；t11_rank2_after_pure_8plus3_66.json；t11_rank2_after_pure_triple_24.json |
| 真8+4最后共面体（单份复验） | t11_small4_exact_gauge.py；t11_grid_8_plane_last_lift.py；t11_grid_8_pure_plane_after_small4.json；t11_grid_8_plane_last_lift.log |
| 主要可读证明 | NATIVE_T11_RANK2_TWENTY_FOUR_CUTOFF.md；NATIVE_T11_RANK2_PURE_8_PLUS_3_CLOSURE.md；NATIVE_T11_PROPER_EIGHT_FACET_CLOSURE.md；NATIVE_T11_GRID33_SATURATION_AND_FAILURE_CHARTS.md；NATIVE_EXACT_CALIBRATED_GRID33_CAPACITY.md |
| 主要可保留短日志 | verify_grid33_native_rectangles.log；verify_grid33_failure_chart_reduction.log；verify_t11_grid_8_pure_facet.log；verify_t11_grid_8_pure_plane.log；verify_t11_rank2_pure_56.log；verify_t11_grid_8_physical.log；verify_t11_rank2_mixed821.log |

本主入口用 --local 调九格回放以读取冻结198角序。如果还归档旧 q16 脚本，可另跑相应前置生成。第 (6,6) 分支中 t11_rank2_pure_56_facet_linear.py 是“共同仿射等式不再排”的辅助中间描述，不为最终排除所必需。t11_grid_all_direct_eight.py 有全格落原 W 的直接八布局计数，最新证明用更简洁的普遍秩障碍代替；不需要它生成的2.6 MB表。七真加四真的 t11_q7_small4_sparse_gauge.py/.cpp/.log 可作为实验档，别把65,321个仿射上包轨当成真非负可行或已排；1.1 MB候选JSON可重建，不是唯一证书。

## B. 余秩二左秩7、十真失衡及前置（可在独立提交中扩展）

以下均须用各脚本所调用的目录内同名前缀 .py/.cpp/.hpp 精确程序和其旧依赖。优先保留这些可读证明、正确入口及已冻结的小数据；对于命令所逐次写出的表，评估是否可由同一入口产生，避免把大表错当不可替代证书。除文稿明确说双核通过者，不能把某脚本的排版当作证明它整条曾复跑。

| 已完成或明确范围 | 文稿 / 入口 |
|---|---|
| t≥10，全部列需要≥2真实失衡 | NATIVE_GLOBAL_AT_LEAST_TEN.md；replay_t9_rank2.py；replay_t9_rank3.py --all-slopes；replay_t9_support.cpp；t9_rank3_replay_state.json（若含在当前根目录） |
| t=10,s=2 全排 | NATIVE_TEN_RANK_TWO_FULL_CLOSURE.md；NATIVE_TEN_RANK_TWO_FIRST_TWO_FAMILIES.md；NATIVE_TEN_RANK_TWO_63.md；NATIVE_TEN_RANK_TWO_441.md；NATIVE_TEN_RANK_TWO_621.md；replay_t10_64.sh；replay_t10_441.sh；replay_t10_621.sh；旧真实 q16 源与主要短日志 |
| t=10,s=3 的相关宽度层 | NATIVE_TEN_RANK3_WIDTH30_EXCLUDED.md；NATIVE_TEN_RANK3_SMALL_SLOPE_MINIMUM.md；NATIVE_TEN_RANK3_WIDTH28_MINIMUM.md；NATIVE_TEN_RANK3_WIDTH28_NINE_TRIPLES.md；replay_t10_rank3_min7.sh；replay_t10_rank3_w28_m9.sh；W30全排，其他结果有短图预算条件 |
| t=10,s=3 恰三真方向全排 | NATIVE_T10_THREE_DIRECTIONS_LOCAL_HALL.md；NATIVE_T10_THREE_DENSE_KERNELS.md；NATIVE_T10_THREE_DIRECTIONS_TERMINAL_DIGEST.txt；replay_t10_three_local_hall.sh；其调用的 replay_t10_three_failure_directions.sh / replay_t10_three_w20_saturated.sh / replay_t10_three_w22_saturated.sh / replay_t10_three_one_spare.sh |
| t=11,s=2 左秩7全排 | NATIVE_T11_RANK2_LEFT7_CLOSURE.md；NATIVE_T11_RANK2_LEFT7_MINIMUM20.md；replay_t11_rank2_left7_closure.sh；replay_t11_rank2_rank7_n20.sh；verify_t11_rank2_left7_83.py / 92.py / 911.py；
| 备注 | N21的真实中小(1,1)终余36项有独立确切重验，不称该模式全七千万图册第二遍完整冷跑。 |
| 高余秩真轴/平面条件 | NATIVE_T11_RESIDUAL_AXIS_AT_MOST_FOUR.md；verify_t11_high_axis_geometry.py |
| 工具独立描述 | NATIVE_JOINT_ADDITIVE_GRID_CAPACITY.md、replay_t11_additive_grid_caps.sh；NATIVE_TRANSPORT_HALL_SPARSIFICATION.md |
| 更早的210、198前置 | replay_t11_q16_certified.sh；replay_t11_821_n19.sh；NATIVE_T11_821_N19_CLOSURE.md；t11_rank2_after_q16_210.json、t11_rank2_after_q16_198.json。老的 N19/近17/近18表可由这些脚本产出，见各具体报告。 |

截至本轮归档未闭：原宽11无条件、t10s3≥4真方向、t11s2剩真7+4两类、t11s3/s4一般；没有额外上传或改旧主分支。
