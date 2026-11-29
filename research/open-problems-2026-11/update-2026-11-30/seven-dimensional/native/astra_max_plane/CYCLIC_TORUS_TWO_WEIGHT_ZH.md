# 循环完全交的矩形二权重精确公式

在复数域取 $2\le a\le b, N=ab-1$，以
\[
 F=x^a-y,\quad G=y^b-x
\]
的齐次闭包作平面完全交；红点为 $(t,t^a),t^N=1$，白点 $(0,0)$。给定 $m\ge1,0\le e\le m$，要求每个红点至少 $m$ 重，白点**恰** $e$ 重。记最低次数为 $p(m,e)$。有
\[
 \boxed{p(m,e)=a e+(b-1)(m-e)+(a-1)\Big\lceil\frac{m-e}{a}\Big\rceil.}      \tag{1}
\]
这是该明确构型的全参数答案；不声称任意一般曲线或笛卡尔格都有此式。$e=0$ 是白值非零，和[不限制白点时的平方公式](10-general-tools-01.md#item-9782bf4e5d81)不同。特别在 $a=b=4,m=5$，$e=0,1,2,3,4,5$ 的最低次数依次为 $21,19,20,21,22,20$；“恰为”不同于“至少”，所以不要求单调。

## 上界：构造

写 $m-e=ah+r,0\le r<a$，以 $X=x^a/y,Y=y^b/x$ 表示 Laurent 单项。对 $1\le j\le a$ 记
\[
 B_j=1-XY\sum_{v+w\le j-1}(-1)^{v+w}(X-1)^v(Y-1)^w,qquad B_0=1.
\]
每个非恒项 $X^iY^k$ 有 $i,k\ge1,i+k\le j+1\le a+1$，所以原指数 $ai-k,bk-i$ 都非负，且原总次 $(a-1)i+(b-1)k\le (a-1)+(b-1)j$。每个红点的 $X=Y=1$，倒数 $1/(XY)$ 的截断误差使 $B_j$ 至少 $j$ 重，$B_j(0)=1$。取 $F^e B_a^h B_r$ 正给(1)的上端。

## 下界：特征投影、整数代价及剥除

令 $d=\deg f$。在作用 $(x,y)\mapsto(\eta x,\eta^a y),\ \eta^N=1$ 下将 $f$ 投影到白点某个非零最低单项 $x^{p_0}y^{q_0}$ 所属的特征，其中 $p_0+q_0=e$。红点成轨，投影后 $f$ 仍满足原条件且 $d$ 不增。若 $F\mid f$，则 $e\ge1$；除去 $F$ 同时降红白各一重、次数降 $a$，归纳即得(1)。$e=0$ 时不会有这一分支。

否则 $Q(z)=f(z,z^a)\ne0$。所有出现的指数同余 $c=p_0+a q_0\pmod N$。设最低指数 $z_0\ge e$，写 $Q=z^{z_0} A(z^N)$，则 $A(0)\ne0$ 且 $(w-1)^m\mid A(w)$，所以最高指数 $z_0+Nj$ 的 $j\ge m$。在原次数上实现 exponent $k=p+a q$ 所付的最低代价为 $\phi(k)=\lfloor k/a\rfloor+(k\bmod a)$。沿一个完整周期 $N$ 增加，$\phi$ 的增量为 $b-1$ 或 $a+b-2$，故
\[
 d\ge\phi(z_0+Nm),\qquad a d\ge z_0+Nm\ge e+Nm.                    \tag{2}
\]
若 $a=b$，则 $N$ 被 $a-1$ 整除，故由特征 $z_0\equiv e\pmod{a-1}$；令 $z_0=e+(a-1)v,\ v\ge0$。若 $a<b$ 且 $e\le a-1$ 则 $c=p_0+a q_0\le a(a-1)<N$，故 $z_0\ge c$ 且 $z_0-c$ 为非负整周期；(2)中的 $z_0$ 可换成 $c=e+(a-1)q_0$。两种情形都可用下式：
\[
 \phi\bigl(e+(a-1)v+Nm\bigr)=bm-h-r+(a-1)\left\lceil\frac{v+r}{a}\right\rceil .
\]
这不小于所需的 $bm-h-r+(a-b)e+(a-1){\bf 1}_{r>0}$。剩余只有 $b>a,e\ge a$，此时(2)直接给 $d\ge bm-h$；其与目标的差是 $(b-a)e+r-(a-1){\bf 1}_{r>0}\ge0$。下界完成。

在 $a<b$，(1)给首次非零白射流与全格的差分恰在 $am+b-2$。在 $b=a+1$ 的首个分歧次数，恰好 $e=m-u$、$1\le u\le\min(m,a)$ 的白阶可到；每层最多一维，所以本族的首跳为 $\min(m,a)$。全类别的尖锐上界可能再多一，见[相邻次数结果](09-curves-and-jets-01.md#item-1372fe248138)。

独立原生模素数矩阵按每个字符直接编所有红点导数约束并检白阶：(a,b)=(2,3),(3,3),(3,5),(4,4),(4,6), m=1…12 的450个参数测试全部吻合，[程序](../programs/10-general-tools-02.md#item-4364ce9e9258)，[日志](../evidence/verification_logs-02.jsonl#L227)。这些测试不是上界或全参数证明的替代。
