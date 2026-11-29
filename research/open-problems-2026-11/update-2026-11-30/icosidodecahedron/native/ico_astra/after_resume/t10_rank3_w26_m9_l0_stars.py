from t10_rank3_m7_raw import *
from t10_rank3_m7_axis_flow import bridgecuts
from collections import Counter
E0=json.loads((P/'t10_rank3_w26_m9_base_graphs.json').read_text())
X=json.loads((P/'t10_rank3_w26_m9_l0_raw.json').read_text());O1=[];C=Counter()
def mask(Y):return sum(1<<j for j in Y)
def intersection(L):
 a=RALL
 for v in L:a&=v
 return a
for z,(u,b,ex,R,DD,g) in enumerate(X):
 E,V,Y,F=E0[u];d=ALL^(Y|ex)
 Q=[j for j in range(30)if ex>>j&1]
 cc=bridgecuts(tuple(Q))
 assert len(cc)<2
 g0=[mask(h)for h in g if len(h)>1];assert len(g0)==2
 M=[(a,tuple(i for i,D in enumerate(DD)if D==(d|a)))for a in g0]
 assert sorted(len(I)for a,I in M)==[3,3]or sorted(len(I)for a,I in M)==[3,4]
 t=[]
 for a,I in M:
  if len(I)==3:
   r=intersection([R[i]for i in I])
   t.append(rk(r,ALL)-rk(r,d|a))
 G=[j for j,v in enumerate(t)if v>=2]
 C[len(V),tuple(sorted(t)),bool(cc)]+=1
 if (len(V)==7 and cc and G)or (len(t)==len(G)):
  O1.append((z,u,b,ex,R,DD,g));C[len(V),'stay']+=1
print('actual W26 compulsory two-origin triple-star',dict(C),flush=True)
(P/'t10_rank3_w26_m9_l0_stars_survivors.json').write_text(json.dumps(O1,separators=(',',':'))+'\n')
