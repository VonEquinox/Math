# 证据分层与复现

本目录首先是研究成果，不是一个自动启动 的集群作业。以下命令须手动选择。**仅运行第一节不会启动研究算法**。不需要付费服务、账号或访问私有工作区。

## 一、先做发布包离线核验（Python 3.10+，仅标准库）
~~~sh
python3 restore.py
python3 restore.py --out /tmp/nmf-q4-replay
~~~
第一条核对所有明文卷的范围、共同内容别名、字节数和 SHA-256。第二条按原名写出源码和证据；不会覆盖任何内容不相等的既有文件。所有来源最初就是文本；原为 gzip 的33份小型 JSON 已解成可读文本，按需再结合固定压缩参数重建原 SHA。没有上传运行时二进制或把压缩包改做编码文本。原始实验机器的绝对盘符不应出现在可执行指南中；已经去除的本机根路径统一改为上面的临时目录。若源码做过这种可移植变换，逐项清单同时给出原稿哈希和交付哈希。

- [源码卷](sources/INDEX.md)：Python、C++、头文件、构建/恢复工具，按原名可检索。
- [证据卷](evidence/INDEX.md)：原始小实例、冻结度型/附属模型输入、双重求解回执、终端输出及明确 unknown。大派生文件的摘要在同目录的 not-shipped-hashes 系列。
- [证明卷](PROOF_INDEX.md)：192份原稿的题目/假设/证明。早期分册的状态是历史值，不能凌驾于最后的全局冻结。

## 二、原问题的冻结、独立交叉检查与重跑边界
最新已双验的八阶最终清单是 rank8_m43_20261129_1927.json，配套 .base.json 与 m43_1927_open_ids.json；九阶为 q49_proper_union_1927.json / q49_rect_unified_1927.json。**452 是候选数上界，不是真反例数。** 纯读取下面的文件即可核对上一冻结的实际结论，无须重跑搜索：
~~~sh
cd /tmp/nmf-q4-replay
cat rank8_m43_1927_fast_delta.log
cat rank8_m43_1927_union_audit.log
cat qa_q49_rectangular_union_1927.log
cat rank8_complete42_fullraw_audit.log
~~~
发布目录 evidence 的 completed-after-frozen-cut 清单收录暂停指令前写完、但晚于最终冻结的一批 **原始整树收据**；可与此前重复，**未另行合并为新的总数**。未完成的树也未补成整树。

从空目录重生第七阶35格（需要 GNU C++17 及 Python；时间/内存显著大于核对已给结果）：
~~~sh
cd /tmp/nmf-q4-replay
python3 run_rank7verified.py 35 --workers 2 --out /tmp/nmf-r7-full
python3 verify_rank7_small.py /tmp/nmf-r7-full /tmp/nmf-r7-small --workers 2
~~~
第六、第七阶的分片定义、度归约、精确停机条件与抽检分开记在第一卷。八阶42格三阶段核验见整层证明的“复验”，并有原始生成代码和末端摘要；43格前缀穷尽见“43格”专题。全量43格历史冻审使用了经过时间戳截断的海量原始中间树、字典缓存与多个规范顺序。**这些中间字节未在本仓库冒充已随附原物**，缺少时不能只对着一个SHA就声称重新证明了该原计算。可先按对应分片的生成器/参数/模式从源重建，核对新输出和终局证据，再运行原审计；尚未进行从本发布包冷启动逐笔重跑全部历史树。用默认mtime重生不等于复原原时间线。各主结果的手推部分不依赖上述时间戳。

## 三、可独立入手的具体证据
以下例的数值/图样与源均已归档。精确 LP、非线性 SMT 或组合重放可能需本机已安装 Z3 的共享库（libz3.so.4），不自动联网安装。
~~~sh
cd /tmp/nmf-q4-replay
python3 bordered_ref_direct_minors.py
python3 qa_positive_dictionary_chromatic.py
python3 independent_hub43_portfolio.py rank8_m43_word_partitions/9x9_89_3337_d4_m8/6.order
~~~
第三条不是所有43格的重算：它核对的是157个无符号形及其具体树证书。最后一节补充的“统一行标度 vs 独立边比例”注释在 [样例](examples/README.md)。其它各小定理的命令写在其原稿及源卷索引，部分脚本是有先后依赖的研究驱动，不宜盲目执行整个目录。
