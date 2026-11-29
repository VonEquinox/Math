"""Direct real construction attempt: keep 13 true mirror pair columns and make previously inaccessible physical vertices single via a free third row. Exact feasibility at weak facet equalities with a pointed residual interval or unique solution."""
from original16_exact_finish import *
from itertools import combinations
def run():
 d=(ONE,O,O,O);B=[];G=set()
 for x,y in combinations(range(30),2):
  z,err=ray(d,x,y)
  if err:z,err=ray(d,y,x);x,y=y,x
  if not err:B.append(minus(z,d));G.update([x,y])
 assert len(B)==13;miss=set(range(30))-G;assert len(miss)==4
 ev=lambda f,v:sumq(mul(a,b)for a,b in zip(f,v))
 L=[max((neg(ev(f,b))for b in B),key=Qkey)for f in E];U=[min([O,ev(f,d)],key=Qkey)for f in E]
 assert all(sign(sub(u,l))>=0 for u,l in zip(U,L));print('13 native double cores; missing',sorted(miss),'loose true physical facet comparisons',[(i,l,u)for i,(l,u)in enumerate(zip(L,U))if l!=u],flush=True)
 for n in range(1,5):
  for S0 in combinations(miss,n):
   F=sorted({i for x in S0 for i,f in enumerate(E)if ev(f,P[x])==O});ineq=[list(f)+[l]for f,l in zip(E,L)]+[[neg(t)for t in E[i]]+[neg(U[i])]for i in F];eq=[i for i in F if L[i]==U[i]];base=[list(E[i])+[L[i]]for i in eq];pv,red=ref(base)
   if 4 in pv:print(S0,'inconsistent mirror row',flush=True);continue
   core=[x for x in red if any(t!=O for t in x[:4])];assert len(pv)==len(core)
   k=4-len(pv);win=None
   for ext in combinations(ineq,k):
    p,v=ref(core+list(ext))
    if p!=[0,1,2,3]:continue
    w=tuple(row[4]for row in v[:4])
    if all(sign(sub(ev(r[:4],w),r[4]))>=0 for r in ineq):
     if all(sign(plus(w,b)[3])>0 for b in B):win=w;break
   print('compatible third-row native singles',S0,'mandatory independent conditions',len(pv),'exact witness',win,flush=True)
if __name__=='__main__':run()
