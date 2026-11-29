# The symmetric extension complexity of the icosidodecahedron is 12

Here “symmetric” means a rotation-equivariant affine extension: the full
icosahedral rotation group \(G\cong A_5\) acts affinely on the bounded
extension \(Q\) and the map \(\pi:Q\to P\) intertwines this with the usual
physical rotations of the regular icosidodecahedron \(P\). The same value
holds if full reflection symmetry is required. **Neither lower bound here
assumes an arbitrary minimum extension has a group action.**

## 1. An equivariant 12-inequality description

Take \(\phi=(1+\sqrt5)/2\). Scale \(P\) so its vertices are the six
\(\pm2\phi e_j\) and the 24 independent signs and cyclic permutations
of \((1,\phi,\phi^2)\). Choose the six unoriented axes \(g_i\) as the
cyclic permutations of the two representatives \((0,\phi,1)\) and
\((0,-\phi,1)\). These are the six opposite-vertex lines of the
corresponding regular icosahedron.

Let \(Z=\sum_{i=1}^6[-g_i,g_i]\). An exposed face of \(Z\) in direction \(v\)
has the perpendicular generators as its varying segments, and all other
segments fixed at their maximizers. It is a facet exactly when those
perpendicular generators span a plane. Direct computation with
\(\phi^2=\phi+1\) shows that the 30 signed vectors
\(\pm(g_i\times g_j)\), \(i<j\), are distinct and are precisely the 30
vectors listed above. In particular no three generator directions are
coplanar. The corresponding support value is the same for all of them:
\(\sum_i |g_i\cdot v|=4+8\phi=4\phi^3\). Equivalently one can check these
simple identities for the positive axis and for
\((1,\phi,\phi^2)\), using coordinate sign and cyclic symmetries to
cover their two orbits.

Thus \(P=4\phi^3 Z^\circ\); the origin is interior, and the vertices of
\(Z^\circ\) are the support-normal vectors divided by their support
values. Since \(h_Z(x)=\sum_i |g_i\cdot x|\), an exact extension is

$$
-y_i\le g_i\cdot x\le y_i\quad(1\le i\le6),
\qquad \sum_{i=1}^6 y_i=4\phi^3 .
$$

The two inequalities already imply \(y_i\ge0\). They permit such \(y\)
exactly when \(h_Z(x)\le 4\phi^3\); any leftover budget can be assigned
to any \(y_i\). The resulting extension is bounded because the \(y_i\)
lie in a simplex and the generator directions span \(\mathbb R^3\).
All rotations and reflections of \(P\) permute the six unoriented
generator lines and act on \(y_i\) by that permutation. Hence the
extension is equivariant even under the full reflection group.

## 2. Every equivariant extension needs at least 12 facets

More generally, suppose a finite \(G\) acts affinely on a bounded
polytope \(Q\), there is an equivariant affine surjection onto a
full-dimensional \(P\subset V\), and the physical action on \(V\) is
linear. If \(P\) is centered with no nonzero \(G\)-fixed vector, then

$$
\#\{\text{facets of }Q\}
\ge \min_{0\ne v\in V} |G\cdot v|.
$$

To see this, take an interior point of \(Q\) relative to its affine
hull, average its orbit, and translate that fixed interior point to
the origin. Its image is 0. Normalize each of the \(m\) facet slacks
to take value 1 at this fixed point, so \(G\) permutes the slacks
without rescaling. The linear part \(J:TQ\to\mathbb R^m\) of this
embedding is injective: a common kernel direction would give a line
in \(Q\). Thus \(J\) identifies \(TQ\) with a \(G\)-invariant subspace
of the permutation representation on \(\mathbb R^m\). Orthogonal
projection onto that subspace commutes with \(G\). Composing it with
the original surjective projection defines a \(G\)-equivariant
surjection \(\widetilde\pi:\mathbb R^m\to V\). Some coordinate basis
vector \(e_i\) has nonzero image \(v\), and the entire orbit of \(v\)
is represented among the images of the \(m\) coordinate basis
vectors. This proves the bound.

For \(G=A_5\) in its ordinary spatial rotation action, the stabilizer
of a nonzero vector injects into the rotations of its orthogonal
plane, hence is cyclic. The possible element orders in \(A_5\) are
\(1,2,3,5\). Thus a nonzero vector has orbit at least \(60/5=12\), with
equality on a fivefold axis. This lower bound applies to every
rotation-equivariant extension, and in particular to every fully
reflection-equivariant one. Combined with the explicit extension,
the symmetric value is exactly 12.

## 3. Reproduction and boundary

The optional standard-library checker `verify_ico_symmetry12.py`
tests the signed cross-product identity, the common support value,
and exact invariance of the generator axes under all 15 root
reflections, all in the field \(\mathbb Q(\phi)\). The unsymmetric
problem remains \(11\le\operatorname{xc}(P)\le12\) in the current
research state: imposing a rotation action is an extra hypothesis.

