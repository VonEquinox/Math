"""Punctured original pentagonal facet, polar 30×31 board and its shared local height cone. No height row is removed; the missing native POLAR VERTEX is an observation column. Every ten-factor must intersect all actual rank-ten subminors that avoid the missing original row. Test increasing # of true protected pentavalent failures via numerical singleton + private-2 demands. Returned strict weights exact integer once replayed."""
from refined_cnf import O,sign,mul,sub
from reflection_search import G
from polar_dd_audit import S,A,B,I,H,dd
from ten_joint_refined_gap import calc
from deleted_ten_half import catalog
from functools import cache
from pathlib import Path
from itertools import combinations
from inspect import getsource
import numpy as np,sys,json,os
h=Path(__file__).resolve().parent;D=h/'puncture10';omit=0;X={j for j,v in I.items()if v};assert omit in X
E=[(i,j)for i in range(30)for j in range(32) if j!=omit and S[i][j]!=O];er=np.array([i for i,j in E],np.uint64)[:,None];ec=np.array([j for i,j in E],np.uint64)[:,None]
@cache
def masks():
 H=[(a,b)for a,b in catalog()if not(a>>omit&1)];M=[]
 for t in(1,0):
  z={v[t]for v in H};M.append(sorted(x for x in z if not any(y!=x and y&x==y for y in z)))
 print('verified actual minor masks',len(H),list(map(len,M)),flush=True);return M
def cat(d,exe):
 W,n=dd(d,exe);R,C=masks();Y=sorted(set((r,c&~(1<<omit))for r,c in W if all(r&w for w in R)and all(c&w for w in C)));return Y,n,W
def allreps(t):
 G0=[g for g in G if g[omit]==omit];u=set(combinations(sorted(X-{omit}),t));Z=[]
 while u:
  j=min(u);v={tuple(sorted(g[i]for i in j))for g in G0};assert v<=u;u-=v;Z.append((tuple(sorted((*j,omit))),len(v)))
 return Z
def setup():
 s=getsource(calc).replace('from gamma_dd_census import er,ec,catalog,weights,E','pass').replace("catalog(d,'/tmp/ico_gam_dd_rank')","cat(d,'/tmp/ico_polar_dd')").replace('de>11*ca','de>10*ca');nu=dict(globals());exec(s,nu);pp=np.asarray([(k,l)for k,(i,j)in enumerate(E)for l,(a,b)in enumerate(E[:k])if i!=a and j!=b and S[i][b]!=O and S[a][j]!=O and sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0],dtype=np.int32);return nu['calc'],pp[:,0].copy(),pp[:,1].copy()
def run(t,k,step,lim):
 c,p,q=setup();A=allreps(t);print('protected exceptions',t,'plus omitted (possibly failed or not)',len(A),'stabilizer orbits',flush=True)
 for i,(j,z)in enumerate(A):
  if i%step!=k or lim and i>=lim:continue
  try:
   r=c(j,p,q,6,64);a,b=r['cost'];print('trial',t,i,z,j,'N,rays',r['ny'],r['nr'],'exact proposal',a,b,'strict'if a>10*b else'open',flush=True);(D/('row0polar_g'+str(t)+'_'+str(i)+'.json')).write_text(json.dumps(r,separators=(',',':'))+'\n')
  except Exception as e:print('uncertified',t,i,str(e),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
