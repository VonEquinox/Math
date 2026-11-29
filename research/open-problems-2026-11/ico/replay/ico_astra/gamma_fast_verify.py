"""All six-row-deletion cases. Independence of original Q(phi) numerical and LP solvers: normalized A is integral ±1; every minor ≤2^25, including after deleting rows/columns. Exact integer modular/positive certificates in C++, plus in Python nonnegative integer counting weights and coverage."""
from positive_orbits import G,fs,F,here,S
from refined_cnf import O,load
from construct_ico import add,neg
from functools import reduce
from fractions import Fraction as Fr
from math import lcm,gcd
from pathlib import Path
from itertools import combinations
import io,sys,json,subprocess,numpy as np
from scipy.optimize import linprog
from collections import Counter
SS=load(False);E=[(i,j)for i,row in enumerate(SS)for j,v in enumerate(row)if v!=O];n=32
A=[[((1 if len(fs[i])==3 else -1)if SS[i][j]==O else 0)for i in range(32)]for j in range(30)]
B=[sum((int(x!=0)<<i)for i,x in enumerate(row))for row in A];assert all(v.bit_count()==4 for v in B)
# Assert over the original algebraic numbers, not by a remembered incidence pattern.
assert len({F[f][1]for f in fs})==1 and all(reduce(add,(SS[i][t]if s>0 else neg(SS[i][t])for i,s in enumerate(row)if s),O)==O for row in A for t in range(30))
def check(D,exe,replay,quiet=False):
 key='_'.join(map(str,D));ano=here/('gamma6_fast_anns_'+key+'.json');X=json.loads((here/f'partial_gamma_cones_{key}_1.json').read_text());G0=[g for g in G if {g[32+j]for j in D}==set(D)];Q=list(map(Fr,X['weights']));assert len(Q)==870 and all(q>=0 for q in Q);den=lcm(*(q.denominator for q in Q));Q=[int(q*den)for q in Q]
 on=sum(Q); 
 if on<=11*den:return False
 c=[0]*30;P=[[0]*30 for i in range(32)]
 # Sum orbit average, retaining integer data throughout (no need to divide).
 for g in G0:
  for t,(i,j)in enumerate(E):P[g[i]][g[32+j]]+=Q[t]
  for j in range(30):c[g[32+j]]+=Q[len(E)+j]
 den*=len(G0);assert sum(map(sum,P))+sum(c)==on*len(G0);Z={v[0]:v for v in X['all']};Xlist=sorted(Z.values());AA=[row for j,row in enumerate(A)if j not in D];H=np.asarray(AA)
 pre={}
 def val(r,J):
  if J not in pre:
   js=[i for i in range(30)if J>>i&1];pre[J]=([sum(row[j]for j in js)for row in P],sum(c[j]for j in js))
  a,u=pre[J];return sum(a[i]for i in range(32)if r>>i&1)+u
 if replay:ann={int(k):z for k,z in json.loads(ano.read_text()).items()}
 else:ann={}
 export={};covered={}
 def gm(a,g):return sum(1<<g[i]for i in range(32)if a>>i&1)
 for raw,J,small,T in Xlist:
  if val(raw,J)<=den:continue
  assert small==0 or val(small,J)<=den
  if raw in covered:export[raw]=covered[raw];continue
  orb={gm(raw,g)for g in G0};o=min(orb);r,j,s,t=Z[o];bad=r^s;L=[i for i in range(32)if r>>i&1];b=[i for i in L if bad>>i&1];assert b
  if replay:y=ann[o]
  else:
   aa=H[:,L];u,sv,v=np.linalg.svd(aa.astype(float),full_matrices=True);K=v[sum(sv>1.e-7):];bb=[L.index(i)for i in b];M=K[:,bb]
   sol=linprog(np.ones(len(bb)),A_eq=M,b_eq=-M.sum(axis=1),bounds=(0,None),method='highs');assert sol.success,(D,o,'LP');z=[Fr(float(1+x)).limit_denominator(1000000)for x in sol.x];q=lcm(*(w.denominator for w in z));y=[int(w*q)for w in z];k=reduce(gcd,y);y=[w//k for w in y];ann[o]=y
  assert len(y)==len(b)and all(w>0 for w in y)
  for g in G0:
   target=gm(r,g);assert gm(s,g)==Z[target][2];w=dict(zip((g[i]for i in b),y));covered[target]=[w[i]for i in sorted(w)]
  export[raw]=covered[raw]
 data=io.StringIO();print(len(D),*D,*B,len(AA),file=data)
 for r in AA:print(*r,file=data)
 print(len(Xlist),file=data)
 for r in Xlist:print(*r,file=data)
 print(len(export),file=data)
 for a,w in export.items():print(a,len(w),*w,file=data)
 v=subprocess.run([str(exe)],input=data.getvalue(),text=True,check=True,capture_output=True)
 if not replay:ano.write_text(json.dumps(ann,separators=(',',':'))+'\n')
 if not quiet:print(v.stdout.strip(),'demand',Fr(on*len(G0),den),'ann-orbits',len(ann),flush=True)
 return True
if __name__=='__main__':
 opts=sys.argv[1:];exe=Path('/tmp/ico_gamma_fast');rp='replay'in opts
 if 'all'in opts:
  Gs=[list(map(int,l.split()[1:]))for l in (here/'gale_stress6_orbit_list.dat').read_text().splitlines()];c=Counter()
  for D in Gs:
   key='_'.join(map(str,D));z=here/f'partial_gamma_cones_{key}_1.json'
   if not z.exists():c['unavailable']+=1;continue
   try:ok=check(D,exe,rp);c['passed'if ok else 'integer obligation']+=1
   except Exception as ex:print('NOT CERTIFIED',D,repr(ex),flush=True);c['failed']+=1
  print('finished',c,flush=True)
 else:assert check([int(x)for x in opts if x!='replay'],exe,rp)
