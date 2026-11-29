# 复现指导

[Q12](derivations/QUESTION12_ZH.md)、[Q13](derivations/QUESTION13_COMPLETE_ZH.md)、[Q14–15](derivations/QUESTION14_15_ZH.md) 的一般推导不是由浮点试算代替。有限数表和整数证书可在空目录中重放。

## 还原源码和输入

从本归档 <code>max_plane/</code> 子目录运行。Python 3加NumPy可还原普通文本与两份数值证明附件；计算用C++17及NumPy。某些发现器需SciPy或SymPy；已冻结的数字不会由发现器一次求解器返回值决定。

~~~sh
python restore.py /tmp/math-cover-layout --verify-only
python restore.py /tmp/math-cover-layout
cd /tmp/math-cover-layout
export OPENBLAS_NUM_THREADS=1
~~~

目标须为空；不会覆盖现有工作。将恢复 <code>astra_max_plane/</code> 和所收录的 <code>astra_cube6/</code>、<code>astra_clifton4/</code> 跨线输入。恢复后即可按原文件名执行下例。查看数学正文请用本库中为浏览器调整过的链接。

~~~sh
python -B astra_max_plane/verify_q13_complete.py
python -B astra_max_plane/verify_sparse_residue_core.py 6
python -B astra_max_plane/seven19_eight_branch_replay.py 206963744 astra_max_plane/certificate_examples/seven19_p8_206963744 /tmp/g206963744
python -B astra_max_plane/seven19_eight_branch_replay.py 210636832 astra_max_plane/certificate_examples/seven19_p8_210636832 /tmp/g210636832
python -B astra_max_plane/seven19_adaptive_first.py replay 186779664 astra_max_plane/certificate_examples/seven19_adp7_186779664 /tmp/g186779664 - 5
python -B astra_max_plane/seven19_adaptive_first.py replay 55644224 astra_max_plane/certificate_examples/seven19_adp7_55644224 /tmp/g55644224 - 3
python -B astra_max_plane/seven19_adaptive_eight.py replay 206598208 astra_max_plane/certificate_examples/seven19_adp8_206598208 /tmp/g206598208 3
~~~

这些图在暂停前均已由候选重建至最后一个价格；归档只核对载荷与原记录，没有重启研究。恢复后 <code>verification_logs/frozen_*</code> 为当时输出。基准 <code>frozen_atlas83.tsv</code> 包含后来已关闭的类，并非最终57类。跨线输入包含五、六维轨道表、六维18张7重真切图上包络和可用五维17面模板；五维旧逐图样本不是全部五维最优解的完整分类。

## 不重复发布什么？

见[省略表](metadata/not_duplicated.tsv)。TeX可生成PDF；全尺寸一次性矩阵、编译缓存与动态LP输入均不作为证明。八维辅助广谱检查用的大轨道表由Clifton–Huang分支给出，本处只保留生成来源，不是上述七维重放依赖。没有保证早期每个探索环境逐字节可还原。恢复后的JSON排序、GZIP压缩戳、NPZ压缩容器可能不同；整数、数组形状和类型、源码及原生输入为判同依据。
