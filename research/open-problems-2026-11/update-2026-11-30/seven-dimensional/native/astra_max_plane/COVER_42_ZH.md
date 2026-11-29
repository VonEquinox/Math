# 六维超立方体：42 重起的整条剩余类

设 \(f(6,k)\) 是用避开原点的实仿射超平面，多重覆盖六维布尔立方体其余全部 63 个顶点至少 \(k\) 次所需的最少平面数。重平面允许。

\[
           \boxed{f(6,42+20m)=103+49m,\qquad m=0,1,2,\ldots .}
\]

[Das–Djaljapayan–Lin–Yu 的已发表论文第 4.1 节、Theorem 5](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i4p37/pdf) 在 \(k\equiv2\pmod{20}\) 时从 \(k=122\) 起解决，\(22,42,62,82,102\) 列为例外。本结果以独立可核的直接构造把该阈值降到 42（不排除还可以降到 22）。

**下界。** 每个非零顶点 \(v\) 的权为 \(1/(|v|\binom 6{|v|})\)，总和是 \(H_6=49/20\)。每个超平面的总命中权至多 1，至少 \(k\) 重覆盖的平面数遂至少为 \(\lceil49k/20\rceil\)。代入 \(k=42+20m\)，下界为 \(103+49m\)。

**上界。** 文件 [cover-42.json](../evidence/objects-10-general-tools-11.jsonl#L5) 中每个七位串 \(b_1\ldots b_7\) 表示一个平面，右边是出现次数。真正的原六坐标平面是
\[
    \sum_{i=1}^6(1-b_i)x_i=1.
\]
七个 \(b_i\) 非负且总和为 5；第七个标签仅用于搜索对称性。该文件的多重数之和是 103；按此原始方程逐项扫描 64 个 0/1 点，原点命中 0 次，61 个非零点命中 42 次，另 2 个点各命中 45 次。没有用任何浮点等式来认证。再添 \(m\) 份每点恰盖 20 次的 49 平面系统，即得上界。这样的 20 重系统在原论文附录中有完整系数，下文亦给可复现的紧凑构造。

**49 平面的 20 重系统。** 对七位串 0001103、0002021、0011111、0101012、0101102、0110111 分别取七个循环移位，分别使用重数 1、1、2、1、1、1。这六种种子来自本次并行研究中六维立方体课题的独立构造。总数为 49，按上述方程验证 63 个非零点恰好均覆盖 20 次，原点始终不取到。

**更多点对点证书。** [cover-62.json](../evidence/objects-10-general-tools-11.jsonl#L6)、[cover-82.json](../evidence/objects-10-general-tools-11.jsonl#L7)、[cover-102.json](../evidence/objects-10-general-tools-11.jsonl#L3) 也分别直接实现 152、201、250 个平面；并非为了证明一般公式所必需。所有证书可用仅依赖 Python 标准库的独立程序逐点核查：

~~~sh
python3 verify_cover_standard.py cover-42.json cover-62.json cover-82.json cover-102.json
~~~

[search_other_residues.py](../programs/10-general-tools-02.md#item-3d718ed7881a) 以各 \(S_7\) 子群的轨道参数化非负整重数，用 SciPy/HiGHS 搜索可行解；验算不依赖此求解器。对子群限制的搜索失败、超时或数值不可行均不作为全局下界。
