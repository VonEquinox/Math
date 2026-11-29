# 六维二元孔的14重严格与自由覆盖恰为35张

下界：若34，放大到极大实迹，可保持0,q上的避开状态；证明见 ../free_pair_release/PRESERVE_TWO_HOLES_ZH.md。七增强标签上三层单位权10,2,1（共63正常非零点；除去q的62点权145），极大非单位面已从原物理几何证得损失≥12。但是本例余量 R=60·34−145·14=10，所以全部列都必须是单位列，共462个可能。若q实中h，七个完好单元、20个完好二元、35个完好三元的总正额分别S,P,T，必须10S+2P+T+2h=10。这里未假定h=0。

与11重使用相同的射影计数、六阶及四阶Walsh分层和原生反代。技术证明在 ../free_pair_release/PROOF_ZH.md 的2至6节。本目录重新参数化所有依赖k,m的常数，尤其穿孔跨边不假定两张。外层七类分拆的单点/双点/三点入射总数依次 (6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(2,10,20)。依次取七个非负行数和34并检查层总数与五邻点差费用，共84配置。高阶留下64轨道、3979个带标号框；69个三元正额方案、289种221定向；没有一个达到非负完整四阶必要式。故不必调用最末低阶整数DFS就排完。独立的大框先选全41型再归约未标单元者，与原枚举逐配置核完整标号质量；带单元者单独由GF₂排除。该独立性只指外层及高框，不冒称完整低阶程序也独立重写。

原生反例正对照另外人为植入18组真实面，程序都从原始64点中恢复。上界真实35面见 ../robust11/three_patterns/positive_real_spectrum/strict-k14-m35.json ，其0,q不命中，62点中40点14次、12点15次、10点18次。标准库 check_pair_small_native.py 可逐点验。故G(14)=G₀(14)=35。最终周期表达式在14给34，并非此例真实值；之后的共同充分阈值27不作最小阈值主张。

从源码复跑：复制本目录的 `src include` 和 `*.py` 至空临时目录，在其中生成 bin，将 src/high.cpp、src/low.cpp、src/alt_high.cpp 分别以 g++ -std=c++17 -O2 编译为 bin/high、bin/low、bin/alt_high（如 alternate_high.py 指定了别名，以脚本中名称为准）。执行 python -B reduce.py 14 34，python -B run.py 14 34，python -B audit_low_budget.py 14 34，python -B positive.py 14 34，python -B alternate_high.py 14 34。当前原始核验日志是 independent-outer14.log、pos14.log、alternate14.log。
