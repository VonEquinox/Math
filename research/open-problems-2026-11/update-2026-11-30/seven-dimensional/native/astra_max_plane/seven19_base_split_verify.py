"""Exact native audit of the known isolated six-dimensional 18-by-7 optimum and all of its seven possible affine split lifts."""
import json,tempfile,subprocess
from pathlib import Path
from verify_seven17_nocut import standard_rank
P=Path(__file__).parent.resolve();L=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];X=[tuple((i>>j)&1 for j in range(6))for i in range(1,64)];A=[[sum(c*d for c,d in zip(l['a'],x))==l['b']for l in L]for x in X];assert min(map(sum,A))==7 and len(L)==18
for i in range(18):assert standard_rank([x for x,h in zip(X,A)if h[i]and sum(h)==7])==6
assert all(l['b']==1 for l in L);Y='\n'.join(' '.join(map(str,l['a']+[2-sum(l['a'])]))for l in L)
with tempfile.TemporaryDirectory()as t:
 e=Path(t)/'search';subprocess.run(['c++','-O3','-std=c++17',str(P/'seven19_base_split.cpp'),'-o',e],check=True);out=subprocess.check_output([e],input=Y,text=True);print(out,end='');Z=[list(map(int,s.split()))for s in out.splitlines()];assert [l[:2]for l in Z]==[[i,0]for i in range(7)]
print('PASS: any seven-cube 19-by-7 cover contracts at every true cut to a six-cube optimum not dominated by the known 18-row example')
