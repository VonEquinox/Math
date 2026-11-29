# A local-to-global support-number obstruction for the icosidodecahedron

## Affine-extension lemma

Let a d-polytope T be a section of a bounded D-polytope Q with r vertices `q_i`. Homogenize, write H for the embedded (d+1)-dimensional target span and (b_i) for the quotient vector of ((q_i,1)) in the c=D−d quotient. Each vertex v of T may be assigned any positive circuit (C_v) of the b_i whose unique normalized barycentric combination maps to v. 'Full' means `rank b(C_v)=c`, equivalently `|C_v|=c+1`. These are genuine positive coefficients; never enlarge a circuit or suppose a degenerate one becomes full in a perturbation.

For every target facet f, the affine functional `ℓ_f≥0` on T extends to a functional `ℓ̃_f≥0` on Q. This follows by supporting-hyperplane extension/Farkas duality for `Q∩H`; equivalently on barycentric coordinates `ℓ̃_f(q_i)=u_{fi}≥0` differs from an arbitrary extension on the slots by a linear combination of the c quotient equations. These extensions can be chosen once row-by-row. For all f incident to v, `u_fi=0` on every slot of `C_v`, because positive barycentric coefficients there average to zero.

**Lemma.** Given any linear relation `∑_{f∋v} λ_f ℓ_f=0` on target H and a vertex v admitting a full positive circuit, `∑ λ_f ℓ̃_f=0` on all of the outer space. The left hand side descends to the quotient (it vanishes on H), and vanishes on the spanning set `{b_i:i∈C_v}`. In particular every column of the nonnegative factor U satisfies precisely this same local linear relation. The equation does not depend on which affine lift of each facet was chosen.

On the regular icosidodecahedron P (30 vertices, 32 facets) each vertex has four incident facets whose affine equations, through that vertex, have rank three. Each vertex produces one local row relation. Let `A∈Q(φ)^{30×32}` collect them (with the actual slack row scalings), and `Γ=ker A`. Its dimension is 7. These are the linear compatibility equations for support-number/parallel-redrawing deformations of P, not the convex inequalities for being a Minkowski summand. When all target vertices have full circuits, every column of U lies in `Γ∩R⁺³²`. In particular if a target vertex has multiple circuit lifts, existence of any full one suffices: the same selected facet lifts vanish on every slot in that full preimage, whether or not it is eventually used as the selected single preimage of v.

## Exact cover certificate: twelve labels if all vertices admit full circuits

Let `B_j` be the four original facets incident to target vertex j. A label with numerical column u≥0 can be used on j only if `u|B_j=0`. Choose one field-exact basis of Γ and denote the 32 coordinate linear forms on this 7-dimensional space by `w_i`. Given a true set J of vertices using one label, the vanishing row indices include the vector-matroid closure of `∪_{j∈J}B_j`. Conversely all candidate block closures are enumerated by starting from the empty flat and adjoining one B_j at a time. A spanning flat cannot yield a nonzero label. The rectangle `{i:w_i not in flat} × {j:B_j ⊂ flat}` safely contains the label. No optional row or column is taken positive. Reduction modulo 65521, φ↦6009, gives only 212 proper nonempty block-generated flats; verification of their exact ranks over Q(φ) ensures the closure calculation discards no true characteristic-zero support. Since rank reduction can only decrease rank, a full-rank modular transition is already full-rank in characteristic zero.

In the order of positive target-cell orbits in `positive_orbits.py`, put weights
```
orbit 0: 13/560,    orbit 1: 17/210,    orbit 2: 61/840,
all other positive cells: 0.
```
The total target weight is 12. For each block closure the above rectangle has total weight ≤1, with only 2 exceptional H₃ types (25 raw blocks). For either exceptional type the entire Γ-subspace on that zero-flat contains no nonzero nonnegative vector: in a basis of its nullspace `H`, a strictly positive combination of all nonzero row functionals `H_i` equals 0. Taking its dot product with x proves that `Hx≥0` forces `Hx=0`. Verification finds each certificate by linear programming but checks the exact strict coefficients and all zero residuals in Q(φ); a numerical inequality is not accepted. Consequently **every genuine allowed factor covers weight at most 1**, whereas all positive cells must be covered; at least 12 labels are necessary.

This rules out width-11 outer sections of P whenever every target vertex admits a full circuit, in any outer dimension. In particular, if the barycentric source is simple (all coordinate inequalities define actual facets at width eleven, see SIMPLE_SOURCE.md), the entire case is impossible. There is no symmetry assumption on a factorization or quotient; symmetry is used only to shorten certification of isomorphic target cases. The result is not an unconditional lower bound of 12; the original possible width-11 construction must have genuinely nonsimple lift incidence. On the polar the relation space has dimension 9, and the stated P-shore weight certificate does not apply.

### Replay
```sh
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_full_vertex_space.py 30
OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_full_vertex_cover.py
```
The accompanying separate 6D count can be checked from just the first script: no nonzero label can be used at more than ten target vertices. Thirty four-slot full supports would require 120 incidences, exceeding 11·10=110. This no-positivity rank certificate is weaker but independent of the covering weights and cone arguments.

## Missing conditions and numerical quotas

For a set D of vertices not known full, replace Γ by `Γ_D=ker A_[V\D]`. Let K comprise the 5-dimensional left-relation space of A. Then `dim Γ_D = 7+|D|−rank K_D`. Its 30 coordinate vectors form 15 distinct projective points paired exactly by actual target antipodes. Removing a single row or two nonantipodal rows does not change Γ. When D is precisely an antipodal pair, Γ_D has dimension 8. A separate stabilized positive cover, verified in `partial_gamma_verify.py 1 0 1`, still has exact dual weight 1227/109 >11 (326 block flats, 13 exact annihilator representatives). At most two target vertices without full circuits are therefore impossible on the P shore, independently of c. A general characteristic-zero numerical component is never inferred from a finite-field equality without checking it.

The stress circuit classification and further D-family refinements are recorded by `gale_partial_{deformation.py,stress.log}`. A missing row which is a coloop in the stress restriction may be restored without changing Γ_D. For arbitrary D the quotient-linear residual of the relation at v is a covector `β_v` on the quotient annihilating `span b(C_v)`. The global stress identities require `∑_v K_{av} β_v=0` for each of the 5 stress coordinates a. Hence if the allowed stress support is a single minimal circuit, the nonzero β_v there are proportional; all their quotient circuit spans must fit in one proper quotient hyperplane. This provides additional metric-independent filters, not a substitute for checking the remaining cases.
