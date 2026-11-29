"""End-to-end controls for highfirst_joint.py: pair graph inversion and low solver on planted real columns.
Uses the explicit known 49-plane exact-20 cover, enlarged by each unit and exceptional shape.
"""
from itertools import combinations
import json,tempfile,subprocess,os
from pathlib import Path
p=Path(__file__).resolve().parent.parent
ix=range(7);E=list(combinations(ix,2));T=list(combinations(ix,3));V=[(i,)for i in ix]+E+T
FE=[sum(1<<i for i in S)for S in E];FT=[sum(1<<i for i in S)for S in T]
freq=[127^(1<<i)for i in ix]+[127^s for s in FT]+FE
def hits(a):return [int(sum(a[i] for i in v)==1)for v in V]
def W(c):return [sum(y*(-1)**(sum(int(h>>i&1)for i in v)%2)for y,v in zip(c,V))for h in freq]
base=[tuple(1-int(k)for k in s)for s,q in json.loads((p/'cover-20-49-cyclic.json').read_text()).items()for _ in range(q)]
assert len(base)==49 and all(sum(z)==20 for z in zip(*map(hits,base)))
hi={(5,),(3,2),(4,1),(2,2,1)}
spec=[(-2,-1,0,1,1,1,2),(-1,-1,-1,1,1,1,2),(-3,-2,1,1,1,1,3),(-3,-1,1,1,1,1,2),(-2,-2,1,1,1,1,2)]
unit=[tuple(1-x for x in b)for b in [(5,0,0,0,0,0,0),(3,2,0,0,0,0,0),(4,1,0,0,0,0,0),(2,2,1,0,0,0,0),(3,1,1,0,0,0,0),(2,1,1,1,0,0,0),(1,1,1,1,1,0,0)]]
allrows=[]
for app in [None]+unit+spec:
 sys0=base+([app]if app else []);high=[a for a in sys0 if a in spec or tuple(sorted((1-u for u in a if u!=1),reverse=True))in hi]
 e=hits(app)if app else [0]*63;co=[sum(z)for z in zip(*map(hits,sys0))]
 assert all(z==20+x for z,x in zip(co,e))
 hw=W([sum(z)for z in zip(*map(hits,high))]);k=20;sg=e[:7];bv=e[7:28];tc=e[28:];ss=sum(sg);bb=sum(bv);tt=sum(tc)
 cd=[sum(nn for y,nn in zip(T,tc)if i in y)for i in ix];pairdeg=[sum(nn for y,nn in zip(E,bv)if i in y)for i in ix];cp=[sum(nn for y,nn in zip(T,tc)if i in y and j in y)for i,j in E]
 dg=[]
 for i in ix:
  s=-k-ss+bb-tt-hw[i];assert s%2==0;dg.append(cd[i]+sg[i]+s//2)
 assert dg==pairdeg
 for r,(i,j)in enumerate(E):
  a=hw[42+r]+k-sum(e)+2*(sg[i]+sg[j]+dg[i]+dg[j]+cd[i]+cd[j])-4*cp[r];assert a%4==0 and a//4%2==bv[r]%2
 low=[x-y for x,y in zip(hw,W(co))];assert all(z==0 for z in low[:7])and all(z%8==0 for z in low[7:])
 allrows.append([z//8 for z in low[7:]])
with tempfile.TemporaryDirectory()as q:
 q=Path(q);f=q/'cases';f.write_text(''.join(f'{i} 0 '+' '.join(map(str,x))+'\n'for i,x in enumerate(allrows)));exe=q/'low'
 subprocess.run([os.environ.get('CXX','c++'),'-O3','-std=c++17',p/'lower_exact.cpp','-o',exe],check=True)
 for i in range(len(allrows)):
  res=subprocess.check_output([exe,f,str(i),str(i+1)],text=True);assert ('SAT '+str(i)+' 0')in res.splitlines()
 print('PASS: 13 planted genuine geometries; every known pair degree and entry parity recovered; 13/13 low systems physically attainable and reported SAT.')

