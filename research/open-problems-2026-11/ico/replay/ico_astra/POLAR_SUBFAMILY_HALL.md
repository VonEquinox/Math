# A Hall-type inequality for selected cone-face factors

This strengthens the independent-column ray capacities of POLAR_NUMERIC_JOINT_CAPACITY.md. The purpose is to certify actual nonnegative rank obstructions beyond both ordinary rectangle covers and a single scalar per factor.

Fix weights w_ij≥0 on positive slack cells, d_j=sum_i w_ij and D0=sum_j d_j. Choose any face-labels F_l; an actual rank-one factor assigned to F_l may use only R_l in column j (empty if j is outside C_l), and its normalized charge in that column is at most the already-verified C_lj. Write a_lij=w_ij u_il v_lj/S_ij. Then a_lij≥0, sum_l a_lij=w_ij, and sum_i a_lij≤C_lj. For a subfamily T let h_j(T)=sum_{l∈T,i} a_lij. For every A⊆T,
  h_j(T) ≤ sum_{l∈T∖A} C_lj + sum_{i∈union_{l∈A} R_l(j)} w_ij.
There is no maximalization of true support: each R_l only upper-bounds the allowed cells. The minimum over A is also the maximum flow in the relaxed network with source caps C_lj, unlimited arcs to allowed cells, and cell-sink caps w_ij. The actual numerical factorization need not attain this relaxed flow.

If an upper bound u_j(T) on h_j(T) is already known, extending T by a single face F yields
  u_j(T∪F)=min(d_j,u_j(T)+C_Fj,w_j(union_{l∈T∪F} R_l(j))).
This is valid even though it uses only some of the possible subfamilies in the exact minimum cut. For width 11, with L more slots after this prefix, if sum_j u_j(T)+L M<D0 the branch is impossible. Evaluate this cut for EACH prospective next member. Discarding one face prospectively is safe: any true completion containing it could order it next, regardless of the order in which a search visits the other faces. Do not assume a sum of these single-candidate marginal bounds is an upper bound: two relaxed bottlenecks may complement one another. In the first implementation this shortcut is disabled.

For the global pentavalent triple D=(0,4,12), 20 original triples are equivalent; their cone has 591 exact golden extreme rays and 3,119 eligible faces. The certificate costs D0=10,684,242 and M=1,000,023, so D0/M=3,561,414/333,341∈(10,11) and same-face aggregate ensures all eleven faces are distinct. Original scalar/column-only search had an explicit timeout and is not a proof. Exact prefix-union search reaches NONE after 77,409 branches with zero complete quota-and-coverage families; it did not use a private determinant. A separate no-private-cell program implements reverse pivots and all pairwise Hall cut filters before searching: of 2,790,703 candidate pairs, 984,878 are compatible with the requirement D0−9M=1,684,035; exact exhaustive replay returns NONE in 74,014 branches, zero terminal families.

Rebuild and replay:
```sh
export OPENBLAS_NUM_THREADS=1
g++ -std=c++17 -O3 ico_astra/polar_gamma_dd.cpp -lgmpxx -lgmp -o /tmp/ico_polar_dd
python3 ico_astra/verify_polar_value_capacity.py 0 4 12 replay table
python3 ico_astra/polar_capacity_coverage.py /tmp/ico_polar_sub_0_4_12.dat 0 4 12
g++ -std=c++17 -O3 ico_astra/polar_subfamily_charge.cpp -o /tmp/ico_polar_subfamilies
/tmp/ico_polar_subfamilies 0 < /tmp/ico_polar_sub_0_4_12.dat
g++ -std=c++17 -O3 ico_astra/polar_family_flow.cpp -o /tmp/ico_polar_families
/tmp/ico_polar_families 0 < /tmp/ico_polar_sub_0_4_12.dat
```
It would be wrong to infer that all triples have been excluded. Two further unrestricted triples (0,2,16) and (0,2,8) have separate exact scalar ray certificates; (0,2,4) on three distinct source lines is a strictly conditional result described separately.
