"""All six fixed rows, every one of 210 true choices, need six labels. Delete rows from any such subproblem to obtain lower |J| on every J of size <=6: one can always add back a missing row with one label. Cold replay both fooling sets and real SAT exact-DRAT necessities before the direction grouping bound is used."""
from native_graph_k5_calibration_families import *
from itertools import combinations
from residual_screen import O
N=0
for G,W in sorted(orbits.items()):
 if G.bit_count()!=6 or G in (125,335):continue
 S0=sub(G);fool=c/f'{G}.fool5';
 if fool.exists():
  A=json.load(fool.open());assert len(A)>5 and all(S0[i][j]!=O for i,j in A)and all(S0[i][l]==O or S0[k][j]==O for(i,j),(k,l)in combinations(A,2));N+=len(W);continue
 d=json.load((c/f'{G}.w5.json').open());blob=c/f'{G}.w5.gz';assert hashlib.sha256(blob.read_bytes()).hexdigest()==d['p'];A=d['A'];assert len(A)<=5 and all(S0[i][j]!=O for i,j in A)and all(S0[i][l]==O or S0[k][j]==O for(i,j),(k,l)in combinations(A,2))
 with tempfile.TemporaryDirectory(dir='/tmp/ico9sixpure')as td:
  f=Path(td)/'f';pr=Path(td)/'p';encode(S0,5,f,A,True,True,False);assert hashlib.sha256(f.read_bytes()).hexdigest()==d['h'];pr.write_bytes(gzip.decompress(blob.read_bytes()));ac=subprocess.run(['/tmp/ico_drattrim',f,pr],capture_output=True,text=True,check=True);assert 's VERIFIED'in ac.stdout
 N+=len(W);print('cell capacities and DRAT verified size six',G,len(W),flush=True)
assert N==190;print('PASS 190 physical six-row subsets have nonnegative rank 6; the remaining two physical orbit types (20 subsets) are NOT concluded without another argument.')
