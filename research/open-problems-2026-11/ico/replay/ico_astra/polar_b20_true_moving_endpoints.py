"""20-vertex actual balanced T of a rank-2 six-dimensional outer. Unique remaining budget20 masks with no old edge missing both endpoints. An affected physical target P lies on [retained y,missing m]. Exactly one unshared T vertex X can serve it; X is between P (allowed) and m (excluded as a present endpoint). Thus X and P have identical mother-facet zero patterns, not necessarily equal values. Include X only as a purely symbolic 2D positive-circuit support with no numerical NMF on it. Row-maximalize relative to BOTH observed and unobserved source supports; never close columns."""
from polar_b20_planar_true_circuits import mk,base,HP,h,intrinsic,permutations
from polar_b20_true_sparse_lift import data
from polar_cutgraph_budget import inf
import sys,subprocess
from itertools import combinations
def payload(k,r):
 V,E,inc,G=inf(k);a=len(V)-r.bit_count();J=[j for j,e in enumerate(E)if any(r>>v&1 for v in e)];assert a+len(J)==20 and all(sum((r>>v)&1 for v in E[j])==1 for j in J);u=r;A=[]
 while True:
  w=len(V)-u.bit_count()+sum(any(u>>v&1 for v in e)for e in E)
  if w==20:A.append(u)
  if not u:break
  u=(u-1)&r
 assert A==[r];return a,[(20+i,a+i)for i,j in enumerate(J)]
def enc(a,X,full,orient,source=False):
 if orient:s=mk(set(range(a)),full,True)
 else:
  from polar_b20_true_sparse_lift import mk as oldmk
  import inspect
  f=inspect.getsource(oldmk).split('def work(')[0].replace('def mk(T):','def zz(T):');f=f[:f.index('aux={};exec(s,dict(')]+'return s';aux={};exec(f,dict(globals(),inspect=inspect),aux);s=aux['zz'](set(range(a)))
 line="for i in range(n):add(V('a',i,l),*(V('b',j,l) for j in range(m) if (i,j) in D))";new="for i in range(n):add(V('a',i,l),*(V('b',j,l) for j in range(m) if (i,j) in D),*(V('b',ax,l)for ax,j in LATENT if (i,j)in D))";assert line in s;s=s.replace(line,new)
 pos=s.index(" print('vars clauses shape")
 s=s[:pos]+""" # Each latent genuinely extreme T vertex lies in the same relatively open one-dimensional canonical segment as its observed p. Its values need not equal p.
 for ax,j in LATENT:
  for cb in combinations(lab,4):add(*(-V('b',ax,l)for l in cb))
  for i in range(n):
   if (i,j)in D:
    for l in lab:add(-V('a',i,l),-V('b',ax,l))
   else:
    W=[]
    for l in lab:
     w=V('latentcell',ax,i,l);W.append(w);add(-w,V('a',i,l));add(-w,V('b',ax,l))
    add(*W)
"""+s[pos:]
 T=set(range(a))|{ax for ax,j in X};
 if source:return s
 aux={};exec(s,dict(vars(base),Ttrue=T,LATENT=X,FULL=full,permutations=permutations),aux);return aux['encode']
def go(k,r,secs,orient,full,rep=False):
 a,X=payload(k,r);B=intrinsic(k,r);print('all true circuit representatives, fully prescribed native T vertices',a,'latent variable T endpoints between the target point and the actually absent single endpoint',X,'total true T vertices tested',a+len(X),flush=True);HP.get=lambda _:B;HP.encode=enc(a,X,full,orient);HP.run(1,secs,rep,k,r,f'polar_b20_latent_{k}_{r}_{orient}_{full}')
if __name__=='__main__':go(*map(int,sys.argv[1:6]),'--replay'in sys.argv)
