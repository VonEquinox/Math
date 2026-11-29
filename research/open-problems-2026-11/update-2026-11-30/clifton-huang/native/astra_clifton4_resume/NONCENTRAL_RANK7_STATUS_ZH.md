# 八实体嵌套低型：图秩五全闭，剩一个具体物理分支

仍限十一维九偶两个不同高原始 \(P\subset Q\)、小朝向、坏原始秩三、00PP或0PQJ。通过旧档几何筛，八实体的剩余物理基可规范为 \(C=\mathtt{c0c}\) 或 \(\mathtt{c28}\)。前者包含 0PQJ 的 c3c 代表（换 C 为 C+J 后组内重排），后者的 c2e 来自换 C 为 C+P 后重排。真实好资格空间 \(W=\langle P,Q,\text{七好}\rangle\) 秩7。

* 图秩≤4由[通用真实图证明](GRAPH_FOUR_TWO_DARK_GROUPS_ZH.md)禁；图秩7由[通用真实进位紧商](DARK_PAIR_REAL_PROJECTION_ZH.md)禁。
* 图秩5：使用[完整15个物理图基的真实读取](GRAPH_FIVE_TRUE_FREE_ZH.md)，每个候选的图内行原始包按同一实际稳定几何搬运，不只取中央的包。若 C 外置而 C 与 C+P 同重4，或附加 P 融合，先用[外置双真纤维](EXTERNAL_C_TRUE_RANK7_CLOSED_ZH.md)剔除。其余用[孤标签实系数](OUTER_LOW_SINGLETON_ZH.md)安全筛，图内三/四行的已证原始包都实保留（包括并非中央的四活跃），逐其余真实物理原始及正负取向，核 P=1 的暗和交换两相位、模型00PP的额外相位及四低次位联动。c0c 余2625标号、c28余45630标号；两个模型各完整排除。CSV中零片段只是分片超过实际终编号，完整标签/轨编号由验收逐条核。
* 图秩6且 C 入 W：低真遍中已迫 C 入 E，三个仍余实体几何各自已[全排](E6_INTERNAL_C_ALL_NESTED_ZH.md)。
* 图秩6且 C 外置：c0c 已由双纤维闭合；c28 若 P 融合亦闭。若五张图外，[两锚实际相位](GRAPH_AT_MOST_TWO_GOODS_ZH.md)否定；若四张图外，[三图好形状](GRAPH_THREE_GOODS_SHAPE_ZH.md)强迫 P 融合，同样否定。恰一图外由紧商一般排。故 c28 只余 P 分在两个不同图块、C 外置、且恰两或三个图外好。

也就是说，**小四嵌套的坏原始秩三全分支，真 W 秩7只剩一个明确有限物理子型：c28、E图六、C 外置、P 分裂、2/3图外**。不是声称整体真秩低也已闭，更不接触非嵌套交三、两高共原始或原始秩四。

图五复算需要真宿主表。对每个 C 由 qfivepool_rebuild.cpp 用参数 f 3f C 0 生成全部3,309,747个标号的物理轨。导出 export_rank7_twodark.py 输入该二进制、C、5；然后 export_graph5_active_packets_param.py 输入全真实图读数日志、宿主表和 C（见通用图五重放）。用 twodark_graph5_packet_check.cpp，对每一模型按 [0,400)、[400,800)、[800,1200) 核全部轨，verify_noncentral_e5.py 逐标签验收。
