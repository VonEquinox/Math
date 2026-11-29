# A rank-two six-dimensional polar residual has at most TWO full local blocks

Take any three of the twelve pentavalent targets having local rank two. Their two-dimensional local residual row spaces all equal the total residual space. Their same common quotient kernel is a line L and every occupied source slot on L has all 24 polar balances. The four-dimensional balanced lower bound (see POLAR_BALANCED_FOURDIM_LOWER.md) forces L to contain at most four source vertices. Every physical triple consists of three noncollinear extreme points. Its true nonzero quotient direction on the common line and affine target dimension two require at least four slots, by the dimension bound s−1−1≥2. Thus each such triple uses precisely four slots. Its circuits are a zero singleton with a two-edge tree on three signed nonzero slots, or a three-edge tree on four signed slots. A cycle requires at least four edges and cannot occur. The option with four nonzero slots but disjoint edge components would use at least five slots for the three edges.
 
Enumerate all actual original marks using the earlier planar-circuit/Γ0 local positivity/private test and retain only authentic line circuits using exactly four slots. There are C(12,3)=220 physical triples, in five H3 orbits. The orbit sizes, number of allowed markings and counts of inclusion-maximal traces of what four slots might jointly cover are:
 
| D | physical | marks | extremal trace count |
|---|---:|---:|---:|
|(0,2,4)|60|6|107|
|(0,2,8)|60|4|83|
|(0,2,16)|20|2|89|
|(0,2,18)|60|3|87|
|(0,4,12)|20|2|5|
|total|220|17|371|
 
On each edge solve h_a+h_b=t_j S_:j, t_j>0, in Γ0, with complete positive original slack zero patterns. Recover all possible joint height faces by both golden-field double-description methods (third vertices assigned singleton only yield their own exact S_j). Every actual shape tuple lies in an enumerated support trace, and each trace is dominated by an inclusion-maximal one; optional allowed positive cells are never forced. For every trace the remaining seven arbitrary outside rectangles must cover all original positive entries the four marked slots cannot reach. No conditions on ANY outside residual or number of other genuine failures are used. Each of the 371 resulting ordinary anchored seven-rectangle formulas is UNSAT, with its CaDiCaL proof checked independently by DRAT-trim and archived. Thus **at most two** distinct local blocks can be full rank when the total rank is 2. Combined with ≥4 genuine local failures, at least two local blocks then have rank one. Total rank three is not excluded and xc(P) remains 11 or 12.

Replay: OPENBLAS_NUM_THREADS=1 python3 ico_astra/verify_polar_ranktwo_three.py --prerequisites. The proof check rebuilds all 371 formulas, not just their solver status messages. 
