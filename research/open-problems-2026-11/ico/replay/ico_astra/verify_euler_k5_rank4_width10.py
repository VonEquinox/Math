"""Verify a ten-term factorization of the unique rank-four K5 residual from all original slack cells, over Q(phi)."""
from contextlib import redirect_stdout
from functools import reduce
from fractions import Fraction
from pathlib import Path
import io,json
with redirect_stdout(io.StringIO()):
    from native_graph_k5_rank4_geometry import Y
from residual_screen import O,add,mul,sign,matrix_rank
x=json.loads((Path(__file__).resolve().parent/'nativeGraph/euler_K5rank4_width10_exact.json').read_text())
U,V=[[[Fraction(z) for z in a]for a in r]for r in x['U']],[[[Fraction(z) for z in a]for a in r]for r in x['V']]
U,V=[[tuple(z) for z in r] for r in U],[[tuple(z) for z in r] for r in V]
assert len(U)==22 and len(V)==10 and all(len(r)==10 for r in U) and all(len(r)==30 for r in V)
assert matrix_rank(Y)==4 and all(sign(q)>=0 for r in U+V for q in r)
assert all(Y[i][j]==reduce(add,(mul(U[i][t],V[t][j])for t in range(10)),O) for i in range(22) for j in range(30))
print('PASS exact width 10, 660 original residual slacks, ordinary rank 4. No width-nine lower or upper bound claimed.')
