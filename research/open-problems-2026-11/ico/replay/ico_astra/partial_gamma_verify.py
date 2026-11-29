'''Rigorously certify (or reject as insufficient) local-deformation lower-bound experiments. In addition to exact positive annihilator certificates, verify every finite-field flat's exact rank, so modular accidental closures cannot remove possible positive target cells.'''
from gale_partial_deformation import *
from positive_orbits import G
from gale_full_vertex_space import ker
from verify_full_vertex_cover import dotq,su,img
from verify_full_vertex_space import val,p
from fractions import Fraction as Q
from scipy.optimize import linprog
from construct_ico import add,sign
from pathlib import Path
from functools import lru_cache
from collections import Counter
import numpy as np,json,sys
def go(drop,sz=1,cone=False,replay=False):
 n=30;S,B,A,C=info();m=len(S);W=list(zip(*ker([r for j,r in enumerate(A)if j not in drop])));D=len(W[0]);H=[[val(y) for y in x]for x in W];allm=(1<<m)-1;key='_'.join(map(str,drop));stab=[g for g in G if sum(1<<g[32+j]for j in drop)==sum(1<<j for j in drop)];E=[(i,j)for i in range(m)for j in range(n)if S[i][j]!=O];tag='cones_' if cone else '';cf=here/f'partial_gamma_cert_{tag}{key}_{sz}.json'
 if replay:
  X=json.loads(cf.read_text());cwits={a:(small,jp) for a,small,jp in X['annihilators']};coneMap={allm^a:small for a,(small,jp) in cwits.items()}
 else:
  X=json.loads((here/f'partial_gamma_{tag}{key}_{sz}.json').read_text());coneMap={r:small for r,_j,small,_p in X['all']} if cone else {}
 scores=list(map(Q,X['weights']));P=dict(zip(E,scores));col=scores[len(E):];w={e:sum(P[g[e[0]],g[32+e[1]]] for g in stab)/len(stab)for e in E};cw=[sum(col[g[32+j]]for g in stab)/len(stab)for j in range(n)];demand=sum(w.values())+sum(x*(1 if j in drop else sz)for j,x in enumerate(cw));assert all(x>=0 for x in [*w.values(),*cw]);assert demand>11,(drop,sz,demand)
 @lru_cache(None)
 def close(a):
  bas=[]
  def red(z):
   z=z[:]
   for i,h in bas:
    f=z[i]
    if f:z=[(u-f*v)%p for u,v in zip(z,h)]
   return z
  for i,z in enumerate(H):
   if a>>i&1:
    y=red(z)
    if not any(y):continue
    j=next(k for k,t in enumerate(y)if t);h=pow(y[j],-1,p);bas.append((j,[(t*h)%p for t in y]));bas.sort()
  R=len(bas);return (allm if R==D else sum(1<<j for j,z in enumerate(H)if not any(red(z)))),R
 # BFS only one representative per *actual* target symmetry orbit at each level. Validate newly generated flats' entire stabilizer orbit rank and closure via real symmetry, no assumed symmetry of a factor.
 visited={0};todo=[0];reps=[];npos=0;ncert=0;certs=[]
 while todo:
  a=todo.pop()
  for b in B:
   if b&~a==0:continue
   ap,rr=close(a|b)
   if ap==allm or ap in visited:continue
   O0={img(ap,g,0)for g in stab};assert O0.isdisjoint(visited) and all(close(z)==(z,rr) for z in O0);visited|=O0;todo.append(ap);reps.append((ap,rr,len(O0)))
 for a,rr,orb in reps:
  I=[i for i in range(m)if a>>i&1];P0,N0=ref([W[i]for i in I]);assert len(P0)==rr
  K=ker([W[i]for i in I]);F=[[dotq(x,z)for z in K]for x in W];r=allm^a;assert sum(1<<i for i,h in enumerate(F)if any(x!=O for x in h))==r
  J=[j for j,v in enumerate(B)if not(v&~a)];wt=sum(w.get((i,j),Q(0))for i in range(m)if r>>i&1 for j in J)+sum(cw[j]for j in J)
  if wt<=1:continue
  small=coneMap[r] if cone else 0
  sw=sum(w.get((i,j),Q(0))for i in range(m)if small>>i&1 for j in J)+sum(cw[j]for j in J) if small else Q(0)
  assert small&~r==0 and sw<=1,(small,r,J,sw)
  bad=r&~small;H0=[h for i,h in enumerate(F) if bad>>i&1];assert H0
  if replay:
   Jp=[];lm=[U]*len(H0)
   for i,vals in cwits[a][1]:Jp.append(i);lm[i]=tuple(Q(x) for x in vals)
  else:
   T=np.array([[fl(z)for z in h]for h in H0],float).T;t=linprog(np.ones(len(H0)),A_eq=T,b_eq=-T.sum(axis=1),bounds=(0,None),method='highs');assert t.success,(a,J,wt,demand);Jp=[i for i,z in enumerate(t.x)if z>1e-7];Y=[su(h[i]for h in H0)for i in range(len(K))];A0=[[H0[j][i]for j in Jp]+[neg(Y[i])]for i in range(len(K))];pi,L=ref(A0);assert pi==list(range(len(Jp)));lm=[U]*len(H0)
   for k,i in enumerate(Jp):lm[i]=add(lm[i],L[k][-1])
  assert all(sign(x)>0 for x in lm)and all(dotq(lm,[h[i]for h in H0])==O for i in range(len(K)));npos+=orb;ncert+=1
  certs.append([a,small,[[i,[str(v)for v in lm[i]]]for i in Jp]])
 result={'drop':drop,'size':sz,'demand':str(demand),'weights':[str(w[v])for v in E]+[str(x)for x in cw],'annihilators':certs,'flats':len(visited)-1,'reps':len(reps)}
 if not replay:cf.write_text(json.dumps(result,separators=(',',':'))+'\n')
 else:assert X['demand']==str(demand) and X['flats']==len(visited)-1
 print('PASS cone-aware',cone,'missing full-circuit conditions',drop,'field dimension',D,'rational dual',demand,'>11,',len(visited)-1,'true flats,',len(reps),'stabilizer representatives, exact positive annihilators',ncert,'/',npos,'conjugates. Required all other vertex slot count',sz,flush=True)
if __name__=='__main__':go([int(x)for x in sys.argv[2:]if x not in ('cone','replay')],int(sys.argv[1]),'cone'in sys.argv,'replay'in sys.argv)
