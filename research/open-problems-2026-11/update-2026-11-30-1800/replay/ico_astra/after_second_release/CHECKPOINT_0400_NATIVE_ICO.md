# 04:00 本地证明进展检查点（未另行发布）

原截半二十面体 (32×30 slack) 的无条件结论仍为11或12。两个公开归档原证明作为只读输入，本目录是此后新增的审计/证明。任何条件排除都不证明整个原形 xc=12。

- 所有 t=10/11 的余秩≤2已经排尽，参考 NATIVE_ALL_RESIDUAL_RANK2_EXCLUDED.md 与一键 replay_t11_all_residual_rank2_terminal.sh.
- t=10，s=3，恰3真实失败核已在上批归档终止；恰4真实核而任三独立本批完整终端并双核。总账 NATIVE_T10_FOUR_GENERIC_KERNELS_CLOSED.md；原非负宽不作对称假设。
- 恰4真实核，任意安排的≥3大类（每类≥3真实列）全排。并发组三个大时横2逆弧，replay_t10_concurrent_three_dense.sh；并发组仅两个大同时第三大为横核，replay_t10_transverse_dense_four_kernels.sh 两真实轴占位和各实精确支撑层，均已完整跑过。恰1大类也全排，分支的七审原稿在 rank3_sign_independent 下的 GENERIC_ONE_BIG_ZH.md、CONCURRENT_TRANSVERSE_ONE_BIG_ALL_ZH.md、NONTRANSVERSE_ONE_BIG_PROGRESS_ZH.md。
- 尚可行的 t=10, s=3 恰4真核只能唯一三核并发且恰2大。下一步两种布置（T横核本身大/小）分别推进。≥5实核还未收束，t=11,s=3/4仍是全题独立主余枝。
- 一个可迁移新工具：无论其它核布置，两个大核若共用3个实际余轴槽，合供至多8真实原生列；由共同源比例产生三对真实端点在同一正射影差向量，允许无穷远。NATIVE_T10_TWO_DENSE_THREE_RAW_AXIS_CONCURRENCE.md 双核14700真配对为0。
- 当前正在推进 T 横核为2真反弧、两个大在并发组三核、另一小为1或2。其共同轴至少2槽（0/1不给小类任何正短）；T 含≥4槽（3槽必须是一个混轴；m=3时模轴最多2，m=2则只可能落A/B轴，左右局部合 b+3 形最多4，供应“大≥3+横2”至少5，矛盾）。新完备必要的符号/容量粗枚举 t10_concurrent_twodense_transverse_small_relax.cpp 覆盖 m=2/3、T四或五、实际小 C∈{1,2}。其几何符号用三值高度允许任意混符号，不能叫实际可实现的因素；物理阶段尚在跑。m3 同号原粗 N≤20，图允许只W20；m3混号粗N≤26、m2粗N≤28。T横核大选项由七审单列推进，不把各案混合。
- 保护 proof 工件：此次长证明的主要复现依赖、日志在本目录。同ID执行器反复断线，恢复只由根作一次普通attach；终端没有“...live 0”完整末行不计已完成，不能用假想持续运行时长代替实际复核。
