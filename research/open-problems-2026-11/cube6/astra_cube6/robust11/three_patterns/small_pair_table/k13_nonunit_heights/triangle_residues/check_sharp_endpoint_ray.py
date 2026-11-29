"""Stand-alone final verifier; Python standard library only; inputs are two small JSON files of explicit primitive integral plane normals and multiplicities. The search engines and exploratory files are not loaded."""
from pathlib import Path
from collections import Counter
from itertools import permutations,product
import hashlib,json,sys
D=Path(__file__).resolve().parent;I=range(7);q=(0,1);strong={(0,4),(1,4),(3,4)};sets=[tuple(i for i in I if s>>i&1) for s in range(128)]
def target(s):
 S=sets[s];r=S if len(S)<=3 else tuple(i for i in I if i not in S);return 0 if not r else 29 if r==q else 28 if r in strong else 26
def count(planes,mask):return sum(m for row,m in planes.items()if sum(row[i]for i in sets[mask])==1)
def check(d):
 f=D/f'h5-endpoint-scale{d}-fixedhigh.json';data=json.loads(f.read_text());assert data['scale']==d;rr=Counter();full=Counter()
 for row,m in data['rows']:
  assert isinstance(m,int)and m>0 and len(row)==7 and all(isinstance(i,int)and i<=1 for i in row)and sum(row)==2
  r=tuple(row);assert r not in rr;rr[r]=m
 assert sum(rr.values())==32*d
 for s in range(128):x=count(rr,s);assert x==d//2*target(s);full[x]+=1
 assert full=={0:2,13*d:118,14*d:6,29*d//2:2}
 G=[]
 for pa in (permutations((2,5,6))if d==6 else [(2,5,6),(2,6,5)]):
  for sw in range(1 if d==6 else 2):
   g=list(I);g[0],g[1]=(1,0)if sw else(0,1)
   for i,j in zip((2,5,6),pa):g[i]=j
   G.append(g)
 out=[];unseen=set(rr)
 while unseen:
  r=min(unseen);ob={tuple(r[i]for i in g)for g in G};assert ob<=unseen and len({rr[w]for w in ob})==1;unseen-=ob;out.append([r,rr[r],len(ob)])
 print('PASS scale',d,'sha256',hashlib.sha256(f.read_bytes()).hexdigest(),'true sheets',sum(rr.values()),'distinct',len(rr),'compressed orbits',len(out),'full hist',sorted(full.items()))
 if len(sys.argv)>1 and sys.argv[1]=='orbits':
  for r,n,o in out:print('(' + ','.join(map(str,r))+'), '+str(n)+', '+str(o))
 return rr,out
r4,o4=check(4);r6,o6=check(6);ri=Counter(r6);ri.subtract(r4);assert sum(ri.values())==64 and any(v<0 for v in ri.values())and all(count(ri,s)==target(s)for s in range(128))
print('PASS signed native integer table for the missing primitive integral class = 6x witness minus 4x witness; positive',sum(max(v,0)for v in ri.values()),'negative',-sum(min(v,0)for v in ri.values()))
print('Any even d>=4: d=4t or d=6+4t, t>=0. No other positive d: odd has a nonintegral target, 2 is the independent signed-cut obstruction.')
