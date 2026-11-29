from polar_balanced_grouped_twelve import pre,vs,neg,nor,add,O,S,h,match
from itertools import product
import json
def create():
 _,_,ms,V=pre([]);std=[0,1,2,3,7,8,16,19,30,50,53,60];opp={i:vs.index(tuple(neg(a)for a in v))for i,v in enumerate(vs)};ps=[(i,j)for i,j in opp.items()if i<j];E=lambda u:nor([add(u[i],u[j])for i,j in ps]);C={}
 for v in std:C.setdefault(E(V[v]),[]).append(v)
 G=list(C.values());assert len(G)==6
 d=json.loads((h/'polar_value_table_full.json').read_text());total=sum(d['demand']);mx=max(sum(v for j,v in p)for r,c,p in d['rectangles']);ys=[(r,c)for r,c,p in d['rectangles']if sum(v for j,v in p)>=total-11*mx];clean=[]
 for matching in match(list(range(6))):
  ix=[];ok=True
  for i,j in matching:
   for a,b in product(G[i],G[j]):
    r=ms[a]|ms[b];c=sum(1<<j for j in range(32)if not any(r>>i&1 and S[i][j]==O for i in range(30)));can=[(k,k0,k1)for k,(k0,k1)in enumerate(ys)if not(r&~k0)and not(c&~k1)];assert can
    t=next(((k,r0)for k,r0,c0 in can if {s for s,x in enumerate(ms)if not x&~r0}=={a,b}),None)
    if not t:ok=False;continue
    ix.append(t[0])
  if ok:assert len(set(ix))==12;clean.append(sorted(ix))
 print('exact two-ray height faces in perfect-matching full-colour templates',len(clean),'of 15')
 with open('/tmp/ico_bal12_templates.dat','w')as f:
  print(len(clean),file=f)
  for v in clean:print(*v,file=f)
if __name__=='__main__':create()
