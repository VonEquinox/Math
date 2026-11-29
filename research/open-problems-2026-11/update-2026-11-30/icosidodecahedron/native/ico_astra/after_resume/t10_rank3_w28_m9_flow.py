"""Widths28 M=9, rigorous necessary partial branch for now."""
from t10_rank3_m7_axis_flow import *
T=Counter();out=[];E1=set()
for E0,meta in G:
 w=meta[0][-1]
 if w!=28:continue
 E=tuple(map(tuple,E0));d=Counter(v for e in E for v in e)
 V=tuple(v for v,n in d.items()if n>=2)
 r=[max((sum(set(e)<=set(x)for e in E)for x in combinations(V,i)),default=-100)for i in range(11)]
 assert r[10]==11 and max(r[i]+10-i for i in range(10))<=10
 for X in combinations(V,10):
  Y=tuple(i for i,e in enumerate(E)if set(e)<=set(X))
  if len(Y)!=11:continue
  E1.add((E,X,Y))
  for b in X:
   for l in range(5):
    for J in combinations([i for i in X if i!=b],l):
     K=set(X)-set(J)-{b};g=merge([{e}for e in Y]+[{e for e in Y if x in E[e]}for x in K])
     c=flow(g);T[l,c]+=1
     if c=='stay':out.append((E,X,Y,b,J,g))
print('necessary literal row classes, width28 M9',dict(T),'raw',len(out),'exact edge sets',len(E1),flush=True)
(P/'t10_rank3_w28_m9_flow.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
