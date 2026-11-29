# 严格梯纪录的多层预算：有限高度、子群罚项与低维截断

令 \(c_1,\ldots,c_n\in\mathbb R\)，\(F\subset(0,\infty)\) 是 \(m\) 个不同目标高度组成的**有限集合**（\(F\) 本身不是加法群）。给每个 \(h\in F\) 非负权 \(b_h\)，将这些权降序记作 \(b_{(1)},\ldots,b_{(m)}\)。令 \(G\le(\mathbb R,+)\) 是包含 \(F\) 的任意**加法子群**，可以取 \(G=\langle F\rangle_\mathbb Z\)，不必闭、离散或为有限秩。记
\[
 w_h=\sum_{\varnothing\ne S\subset[n]:\,\sum_{i\in S}c_i=h}\frac1{|S|\binom n{|S|}},\qquad
 L=\sum_{j=1}^{\min(m,n)}\frac{b_{(j)}}j,\qquad
 L_- =\sum_{j=1}^{\min(m,n-1)}\frac{b_{(j)}}{j+1}.
\]
取空和为零。

**可直接使用的联合预算。**
\[
 \boxed{\ \sum_{h\in F} b_h w_h+
     \frac{L-L_-}{2n}\,\#\{i:c_i\notin G\}\ \le L.\ }
\]
这里仅对无罚项容量 \(L\) 主张一般锐性（让高度为 \(h,2h,\dots\)，按降序配置各权，\(c_i=h\)）；不主张前面2的常数已经最优。\(n=1\) 包括在内。

**证明。** 对均匀随机排列记严格正纪录为 \(R_1<R_2<\cdots\)。[双梯公式](02-near-unit-stability-01.md#item-dcd1c2b11a23)给 \(w_h=\mathbb E\sum_{j:R_j=h}1/j\)。沿任何排列，不同命中高度使用不同纪录号，且至多有 \(n\) 个。因此逐排列加权分数至多 \(L\)。以 \(U\) 表示第一严格正纪录的高度（允许不存在）。若 \(U\notin F\) 或不存在，则所有有效纪录的编号至少为2，逐排列分数至多 \(L_-\)。故若 \(A=\Pr(U\in F)\)，就有
\[
          L-\sum b_h w_h\ \ge (L-L_-)(1-A).            \tag{1}
\]

再用[双端不重叠证明](02-near-unit-stability-01.md#item-dcd1c2b11a23)里的加法群环恒等式
\(\mu=L_++L_--L_+L_-\)。保留不属于 \(G\) 的高度时，若一个正梯高度在 \(F\subset G\)，一个负梯高度在 \(G\) 外，则二者的和仍在 \(G\) 外，故
\[
 \mu^{G^c}\ \le L_+^{G^c}+L_-^{G^c}-L_+^F L_-^{G^c}
\]
为逐系数不等式。应用线性函数 \(\Phi(z_S[h])=(n-|S|)!/n!\)。每对从相反两端取得的完整首梯不重叠，因此无需独立性，乘积所计正是“正首梯在 \(F\)、反向负首梯存在且在 \(G\) 外”的联合概率。于是
\[
 \#\{i:c_i\notin G\}/n
 \le\Pr(U\text{存在且在 }G\text{外})+
       \Pr(V\text{存在且在 }G\text{外},\,U\notin F)\le2(1-A).
\]
结合 (1) 即得。

**等权及维数边界。** 若每个 \(b_h=1\)，\(L=\mathcal H_{\min(m,n)}\)，这是 \(n<m\) 时尖锐的 \(\mathcal H_n\)，不是 \(\mathcal H_m\)：取 \(c_i=h\)，目标包含 \(h,\dots,nh\)，再添任意未命中正高度即可。在 \(m<n\) 时 \(L-L_-=m/(m+1)\)；在 \(m\ge n\) 时 \(L-L_-=1\)，此时得到更紧的外群坐标界
\[
 \#\{i:c_i\notin G\}\le 2n\big(\mathcal H_n-\textstyle\sum_{h\in F} w_h\big).
\]
对 \(n\ge m\)，等权原容量 \(\mathcal H_m\) 的全部等号见[平行容量及其分类](03-joint-capacities-01.md#item-2ce617cb6a58)。

若另知任意非空小于 \(q\) 项的系数和不在 \(G\)，还可先按首次回到 \(G\) 的时间压缩，再对至多 \(\lfloor n/q\rfloor\) 个完整块使用无罚项不等式，从而得到上界 \(\sum_{j\le\min(m,\lfloor n/q\rfloor)} b_{(j)}/(qj)\)；见[完整分块与等号](03-joint-capacities-01.md#item-f2dd13be3de1)。这是另一条可叠加的子群信息，不能把这里只得到的各项独立当成随机事件。
