# Clifton–Huang 猜想的四重覆盖：有限维定理与研究资料

允许任意实系数、允许重复超平面，并要求每张都不经过原点。已得到计算机辅助的精确结果：
$$f(6,4)=12,\quad f(7,4)=13,\quad f(8,4)=14,\quad f(9,4)=15,\quad f(10,4)=16.$$
**十一维仍为16或17；充分大维数的 $f(n,4)=n+6$ 未解决。** 五个有限值不能替代无限维证明。

|维数|原生 Markdown 证明|
|---|---|
|6|[为什么需要 12 张](native/EXACT_F6_4_ZH.md)|
|7|[为什么需要 13 张](native/EXACT_F7_4_ZH.md)|
|8|[为什么需要 14 张](native/EXACT_F8_4_ZH.md)|
|9|[为什么需要 15 张](native/EXACT_F9_4_ZH.md)|
|10|[为什么需要 16 张](native/EXACT_F10_4_ZH.md)|

### 工具与未决分支
* [四维九面：845个有标号真迹多重集、27类](native/REAL_FOUR_DIMENSION_NINE_CATALOG_ZH.md)；[五维十面：2409个有标号真迹多重集、23类](native/FIVE_DIM_TRUE_TEN_CATALOG_ZH.md)。这两个目录包括非极大真迹；分类的是点上命中集合，并非宣称全部法向唯一。
* [十一维九偶分母仍未排完的分支及依赖](native/ELEVEN_NINE_BRANCH_INDEX_ZH.md)。最新515866是中央一条子路所需考虑宿主的上界，不是可行解数。
* [四正系数超平面的全参数权界](native/FOUR_POSITIVE_EXACT_ALL_ZH.md)。在最后的余类中，一致负系数和双例外负系数的最优类型从有效支撑332开始切换；这是独立子问题，不是整个四覆盖猜想。
* [保留的旧证明错误与正式替代](native/SIX_FOUR_SHARED_PAIR_AUDIT_ZH.md)。旧版§123不能再作证明使用。
 
### 全部推导、代码与证据
[进入可直接阅读的完整研究门户](portal/README.md) · [按原始文件名查找](portal/索引.md) · [标准库还原与校验脚本](portal/restore.py)。全量包括355篇主目录中文文稿、逐支代码、整数证书、轨道原始表及失败搜索的边界；无需先解压一个大包才能看论证。门户按推导、程序、数据分卷。需要原生目录时按门户说明还原，每份资料和全树都有 SHA-256 核对。

[原始论文 Clifton–Huang](https://www.math.emory.edu/~hhuan30/papers/cube_cover_3.pdf) 给出 $n+5$ 下界和猜想；[Das 等期刊版](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v33i4p37/pdf)列为猜想16。此档属于研究记录与可重放的计算证明，不声称已通过同行评审。
