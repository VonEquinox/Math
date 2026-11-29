# 七维 \(f(7,7)=20\)：复验证书入口、无环依赖图和归档范围

主文：[定理与原始二十张构造](SEVEN_7_7_EXACT_20_ZH.md)。本页的机器可读无环图为 verification_logs/seven19_proof_dag.json。本页的命令从包含 astra_max_plane 与 astra_cube6 两个目录的项目根运行。终端建议使用同一 C++17 编译器以及 NumPy/SciPy；只有部分六维候选价格产生需要 HiGHS，最终给出的负结论必须用真实整数验证。各独立重放用不同空工作目录，不覆盖以往证据。

## 依赖 DAG

以下箭头表示“右边证明必须先接受左边结论”，不是文件上传时间。

    1..6维张数下界 -> 真图无重复、无三环 -> 各次原生折叠容量
    六维18/7无真实切三角 -> 七维真图无四圈 -> p <= 10
    六维18/7至少7真正切 -> 七切双星与匹配反证，后续第一折配额
    五维真实17/7切6完整模板 -> 六维禁止单折为该模板 -> 第二真折配额
    四维15/16真切图谱 -> 任意真实四维分区联动 -> 部分原生价终端
    五维17/7 C6弦分类 -> 最晚八切的真实固定商二分
    Cramer完整原生目录 + 全实保原切图正规化 -> 允许楔／极大非切编码
    p0..4完备; p9,10完备; 固定档外四个p7+四个p8完备 -> 83图
    83图的15个五切 + 已证先序31个六至八切 -> 冻结37
    冻结37 + 原生楔整族214证明 -> 后续完全极大非切证明合法
    p9,10已证 + 截至最后八切的必要已关图 -> 最后一幅八切图的两档
    全八切已证 -> ad=4 的两个剩余六切整图证明
    全83图各自零未决 + 上界的真实127点代入 -> f(7,7)=20

不把“把非切扩大成真切”偷换为原来已经真切；任一真切替换提高切数或产生独立低维禁重复。选用的历史 frozen 文件未含尚待证明的高档。尤其最终八切不反用最后两个六切的 ad=4。完整物理涵盖与全实 Lubell 权见 [作用域审计](SEVEN19_END_TO_END_SCOPE_AUDIT_ZH.md)。

## A. 原值、几何目录、低维前置

* 上界：certificate_examples/small7_k7_m20_split.json 为原始整数法向与重数。运行 verifier（下方独立证据登记）；不假设图对称。
* 六维真图无切三角：astra_cube6/triangle7proof/replay_triangles.py；全部474/579个真三角根组分，整数候选价模板在同目录 integer_price_hints.tsv，明确早期图编号在 small3proof/early_graph_ids.txt。候选价可由 HiGHS 建议，不接受 solver NO 作为证明。该全量前置的存档冷通过已实际查到；此次新跑审阅原全账与最后6个原耦合实例。复验全量示例：

      python -B astra_cube6/triangle7proof/replay_triangles.py --work /tmp/fresh-triangle6 --jobs 2

  可加 --base 指向已严格重建的非切目录和同一候选图输入；这个可选重用只缩短前缀，非必要。附的历史冷末行在 verification_logs/end_to_end_scope/six18_no_triangle_historical_cold.log。
* 六维18/7至少7切与独立真楔验核：

      python -B astra_max_plane/six18_sevencut_replay.py /tmp/fresh-true-cut-6
      python -B astra_max_plane/six18_sevencut_replay.py /tmp/fresh-true-cut-6-tail --reuse-established-six

  第一条重新算10,176,970,974个前缀，可能长。第二条从已由两条独立发生成批严格比对的4271个完整有号高谱重放全部余票，并重新生成和排完楔分支。本次实跑第二条全通过；可复现的小修让楔端读取自己刚重建的原生 nonedge.bin，不再要求在源目录保存大缓存。
* 五维6切完整模板及单折不可能、C6的弦：

      python -B astra_max_plane/five17_no_single_lift_replay.py
      python -B astra_max_plane/five17_cycle_support_replay.py

  两条此次均冷过。第一条384个有标记轨、46,080个带号模板、62价全核，最小严格差1；第二条固定6圈无弦的后续分档3392谱、3410证节点。任意分区若刚用低维整数预算，勿错误要求非真切链的五维商至少7真切。
* 四维15/16整图册的独立物理编译/复算入口：

      python -B astra_max_plane/four15_16_graph_hull_replay.py /tmp/fresh-four-cut-atlas

  若该版本只接受默认位置，见 SEVEN19_THREEFOLD_CUT_CAPACITY_ZH.md 的位置参数说明。真实4D最小7切有短纯数学证，15/16张的整数图册分别331/53,391。代码逐副本核真实半空间与投影，不依赖高维图树。
* 三维基础确切响应：

      python -B astra_max_plane/threeD_cut_exact_response.py

  这为六切最后一图218400768的可选四折重证提供一份更强几何工具；**不承担统一无四折主下界**。

## B. 真图初始边界与完整83册

    c++ -std=c++17 -O3 astra_max_plane/seven19_independent_scope.cpp -o /tmp/native-7d-graph-scope
    /tmp/native-7d-graph-scope astra_max_plane/verification_logs/frozen_atlas83.tsv astra_max_plane/verification_logs/frozen_graphs.tsv

    python -B astra_max_plane/seven19_walsh.py 2
    python -B astra_max_plane/seven19_threecut_replay.py /tmp/native-7d-threecut
    python -B astra_max_plane/seven19_four_forest_replay.py /tmp/native-7d-fourcut

    SEVEN_CERT_FOLDER=seven_19_girth8 python -B astra_max_plane/seven19_girth_replay.py /tmp/native-7d-higher
    python -B astra_max_plane/seven19_girth_replay.py /tmp/native-7d-higher

零切是逐张前沿的纯加权矛盾；一切全7层型的整数重数为0，见作用域审计及 verification_logs/end_to_end_scope/0-1-2-fresh.log。四切另有四匹配的短手证。低边数与围长高档此次均实际新跑通过。手证的四个旧七切双星、四个档外旧八切与七类9/10切的确切对应，见独立带标号表。图证八切档外旧高权列和临界低权列均核过；极大+标准楔，不假定后来才证的纯极大正规化。因无三四圈就有 p≤10，早期11–13的大程序从逻辑上非必要。

## C. 全部15个五切原图

前9图：

    python -B astra_max_plane/seven19_five_graph_replay.py /tmp/native-7d-five-first-nine \
      220201088 218103940 220332032 184549508 44171265 86050816 206569600 219152512 144737280

此组此次重新全过，坚持每图6414个原谱，包括后两次八标签小树。其余六图：

    python -B astra_max_plane/seven19_p6_complete_replay.py /tmp/native-7d-five-path
    python -B astra_max_plane/seven19_y221_complete_replay.py /tmp/native-7d-five-y221
    python -B astra_max_plane/seven19_arm311_complete_replay.py /tmp/native-7d-five-arm311
    python -B astra_max_plane/seven19_four_arm_complete_replay.py /tmp/native-7d-five-fourarm --quick
    python -B astra_max_plane/seven19_response_subcover_replay.py /tmp/native-7d-five-shared-low
    python -B astra_max_plane/seven19_final_five_replay.py /tmp/native-7d-five-final --independent
    python -B astra_max_plane/seven19_last_five_integer_replay.py /tmp/native-7d-five-final-independent-high

最后两图的共同低阶、实际同一组原行的几何上界、以及 K≥12 的另一整束证来自不同程序，已归档旧全证；最新一次将九常规、五切长路、Y、3-1-1与四臂均从真原生几何冷验，另两图额外交叉重放状态另见源日志。本章没有借用八切或最终6/7切。

## D. 全68个真6/7/8图，含楔的先序闸

    python -B astra_max_plane/seven19_ordinary_phase_replay.py /tmp/native-7d-all-true-graphs
    python -B astra_max_plane/seven19_ordinary_phase_replay.py /tmp/native-7d-all-true-graphs --run

第一命令只打印完整顺序和参数。第二按冻结0记录的取得次序实际重算每图；在冻结37之前的31图之后，自动插入六/七切全部214个实楔的验核。早期两个纯手证图给出章名，需按本页 DAG 单独查其短证明。末八切有两个分档完整入口，末十普通图有合并入口。若给一个或几个具体掩码，**单图复核只核指定图，不代替该点需要的前置证明**。

有些旧促升树首次运行时未打印全路径；恢复的确切冻结配方在 verification_logs/earlier_promotion_replay_recipes.json，来自原工具的文字清单，或重新匹配每层完整物理分支计数及价末叶存在性。恢复配方的索引脚本绝不等于复核价；正常真实重放会重新精确计价。已能从表中直接挑选任一图的真实原生证明。普通主复验刻意用最小的无四折路线完成218400768；可另跑 seven19_final_ten_replay.py /tmp/native-quad-alt 218400768 --alternate-quad，独立核四折数与几何四叶。

## E. 存档应保留而非夹带重建缓存

1. 本主文、作用域/依赖文、按83图的精确登记、33余历史 frozen JSON、实际价格与紧模板、原始20行方程。所有真图位编码是增广标签0..7字典序28条边。一次哈希来自个别文件、或按原始路径排序的哈希清单聚合，不能替代正确性证明。
2. 路径表中所有包含的 C++/Python 源及小数据（Cramer图册、五维无弦/紧模板、原生有效低维整数价、true4d/4d16graphs.tsv 与 true4d/check/15_8to12.tsv 两份已核小表、五维上包络 astra_cube6/small/mg-7-17.txt 与 five7-negative-graphids.txt、被明确需要的六维真实覆盖分类程序/数据）。本工作保存的是可读代码/证明/证书，不保存优化器状态。
3. 快照下的重要冷末行和阶段状态：“零未决”的直接数学证据是原生重放，不是仅存几百兆工作缓存；为了可追读，已复制各个最终档日志的配置、计数和必要检查尾。不要把尚在跑的附加回放算成已通过，也不要把新运行前置与原来的冷证混称同一次。
4. 多余派生角度大表、sparse 矩阵、编译可执行文件、临时掩码缓存不需存档，只记录从源重建的命令及散列/列数。输出留在用户指定的私有任务空间，未修改旧仓库或对外发布。
