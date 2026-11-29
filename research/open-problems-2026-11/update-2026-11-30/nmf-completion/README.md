# 非负低秩补全续档

原问题的保证数仍为 **42 ≤ K(8) ≤ 44、48 ≤ K(9) ≤ 54**。本轮可复验的八阶枚举为 39,385/40,024，余 639；九阶余 440。中断前验证的 39,389/436 与当前恢复盘数字分开。

- [43 格、10×9：两条无观察零行足够精确补到秩 8](native/nmf_q4_resume_2038/Q4_43_TWO_CLEAN_TARGETS_ZH.md)
- [恰九个匹配零的全部情况](native/nmf_q4_resume_2038/Q4_43_EXACT_NINE_ZERO_MATCHING_COMPLETE_ZH.md)；[最高行度 6 时恰十零的闭合](native/nmf_q4_resume_2038/Q4_43_TEN_ZEROS_ROWMAX6_ZH.md)；[最高行度 5 至少需十四零](native/nmf_q4_resume_2038/Q4_43_ROWMAX5_AT_LEAST14_ZEROS_ZH.md)。这些是特定剩余尺寸的必要条件，不等于排掉无符号整度型。
- [23 格迫出长路径的精确数值例](native/nmf_q4_resume_2038/NUMERIC_PRIVATE_PATH_UNIQUE_TOPOLOGY_ZH.md)：唯一性结论只在已写明的支撑模型内。
- [固定每行两个标签，完全三列的 ∃ℝ 完全性](native/nmf_q4_resume_2038/THREE_COLUMNS_TWO_FIXED_LABEL_ETR_ZH.md)；[四四供体法的 47/48 边界](native/nmf_q4_resume_2038/BALANCED_DONOR_BOUNDARY_47_48_ZH.md)。均为工具的范围，不是原保证数阈值。
- [双枢轴、三余行及其他已有工具笔记](native/nmf_q4_resume_2038/COLD_Q4_MATHEMATICAL_CHECKPOINT_20261129_2049_ZH.md)。

从本续档目录运行 `python3 restore.py nmf-completion --out /tmp/nmf-new`。早期来源、不可省略的底表与再生成说明见 [基线复验](../../nmf_completion/REPRODUCE.md)。会话拒绝执行的未存证明及计算不作为档内结果。

[八阶已完列举的只读审计回执](records/receipt-audit/index.json)保留八分片的原数据和目标原生文件名（另含两份作为输入的冻结二进制表，不是执行程序）。完整还原后，在输出目录下运行 `cd nmf_q4_resume_2038 && python3 -B audit_q4_recovered_cut.py` 可重验当前八阶台账；这不启动新搜索。
