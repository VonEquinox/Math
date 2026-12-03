# 论文草稿

这里收录八篇英文数学论文草稿。每篇附可编译的 LaTeX 源码和 PDF。涉及计算证明的论文还提供复验入口，并说明生成器、证书及所执行的检查。各篇的正文和补充材料请在其对应目录中查阅。

这些稿件由 AI 辅助整理，供数学审阅。作者署名待定，稿件未经过同行评审。

| 论文 | 主结果 | 文件 |
| --- | --- | --- |
| 01 高阶数值域 | 两个等宽非圆盘的显式矩阵构造，以及跨压缩秩的推广 | [PDF](01-numerical-ranges/01-numerical-ranges.pdf) · [LaTeX](01-numerical-ranges/main.tex) |
| 02 精细矩形覆盖 | 正多边形松弛矩阵的精细矩形覆盖数严格小于非负秩的显式反例 | [PDF](02-refined-rectangle-coverings/02-refined-rectangle-coverings.pdf) · [LaTeX](02-refined-rectangle-coverings/main.tex) · [有限域复验](02-refined-rectangle-coverings/verify.py) |
| 03 删点网格 | \(7\times7\) 直线网格删除一个交点后，37 重消失的最低次数为 259 | [PDF](03-fat-point-grids/03-fat-point-grids.pdf) · [LaTeX](03-fat-point-grids/main.tex) · [C++ 复验](03-fat-point-grids/verify.cpp) |
| 04 非负矩阵补全 | 普适补全阈值的渐近阶，以及低秩阈值的精确计算 | [PDF](04-nonnegative-completion/04-nonnegative-completion.pdf) · [LaTeX](04-nonnegative-completion/main.tex) · [复验](04-nonnegative-completion/README.md) |
| 05 布尔超平面的权重与覆盖 | 极大截迹的尖锐权重缺口、近单位权的判据及固定维数大重数覆盖的最终公式 | [PDF](05-boolean-hyperplane-weights/05-boolean-hyperplane-weights.pdf) · [LaTeX](05-boolean-hyperplane-weights/main.tex) · [说明](05-boolean-hyperplane-weights/README.md) |
| 06 正多边形的精确非负秩 | 25–32、37–48、58–64 边的精确非负秩分别为 10、11、12，含正 58 边形的分阶段证明 | [PDF](06-regular-polygon-ranks/06-regular-polygon-ranks.pdf) · [LaTeX](06-regular-polygon-ranks/main.tex) · [复验](06-regular-polygon-ranks/README.md) |
| 07 六维全重数与七维七重覆盖 | 六维的全重数公式及阈值 32，七维七重覆盖数 \(f(7,7)=20\) | [PDF](07-six-and-seven-dimensional-covers/07-six-and-seven-dimensional-covers.pdf) · [LaTeX](07-six-and-seven-dimensional-covers/main.tex) · [复验](07-six-and-seven-dimensional-covers/README.md) |
| 08 超立方体的四重覆盖 | 维数 \(6\le n\le10\) 时，四重覆盖数 \(f(n,4)=n+6\) | [PDF](08-fourfold-hypercube-covers/08-fourfold-hypercube-covers.pdf) · [LaTeX](08-fourfold-hypercube-covers/main.tex) · [复验](08-fourfold-hypercube-covers/README.md) |

在各篇目录中用 TeX Live 的 `pdflatex` 运行 `pdflatex -halt-on-error main.tex` 两次以生成 PDF 并解析交叉引用。
