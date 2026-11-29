# 七维超立方体的七重覆盖：精确值 20

过原点的超平面不准使用，允许任意实系数和重复超平面。覆盖对象为 127 个非零布尔点。20 张构造覆盖各点至少七次；计算机辅助下界严格排除 19 张。

- [定理、推导与 20 张原始构造](native/astra_max_plane/SEVEN_7_7_EXACT_20_ZH.md)
- [端到端作用域审计：原实系数、真切图及无循环依赖](native/astra_max_plane/SEVEN19_END_TO_END_SCOPE_AUDIT_ZH.md)
- [逐阶段从干净目录复验](native/astra_max_plane/SEVEN19_REPLAY_PHASES_ZH.md)
- [83 幅图逐项证据登记](native/astra_max_plane/verification_logs/seven19_registry83_frozen0.tsv) · [机器可读依赖图](native/astra_max_plane/verification_logs/seven19_proof_dag.json)
- [完整楔形正规化](native/astra_max_plane/EXACT_NONCUT_WEDGE_NORMAL_FORM_ZH.md) · [共同切换容量](native/astra_max_plane/SEVEN19_JOINT_CUT_EXCHANGE_ZH.md)

复验从本续档目录调用：
```sh
python3 restore.py seven-dimensional --out /tmp/math7-replay
cd /tmp/math7-replay
python3 verify_upper.py
python3 -B astra_max_plane/seven19_ordinary_phase_replay.py /tmp/math7-graphs
```
末条默认列出实际命令，加 `--run` 才执行。需要 C++17、NumPy/SciPy、若干长时枚举；完整低维前置和最后十图入口见逐阶段文档。历史已核证书和本轮重新冷验并列记录，不是宣称一次运行重现了所有历史计算。编译缓存、巨大的可重建中间张量和非必要临时目录不随附。
