"""Every contracted width-ten true polar 5D model on surviving 29 facets has <=3 short circuits; padded source height 0 at omitted row forces all ten labels to obey every local two-row pentavalent block except the two affected old marks and <=3 others. Enumerate all three possible further exceptions (unused ones harmless) modulo the *physical* stabilizer of the one deleted vertex; numerical restricted rectangle quotas on all original 32 punctured columns."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from inspect import getsource
import numpy as np,subprocess,json,sys,os
from polar_dd_audit import S,A,B,I,H
from refined_cnf import O,sign,mul,sub
from reflection_search import G
from ten_joint_refined_gap import calc
h=Path(__file__).resolve().parent;D=h/'puncture10';X={j for j,v in I.items()if v};J={j for j in X if B[j]&1};assert J=={0,2}and len(X)==12;ix=[(i,j)for i in range(1,30)for j in range(32)if S[i][j]!=O];er=np.array([a for a,b in ix],dtype=np.uint64)[:,None];ec=np.array([b for a,b in ix],dtype=np.uint64)[:,None]
def reps():
 G0=[g for g in G if g[32]==0];assert len(G0)==4;allQ=set(combinations(sorted(X-J),3));re=[]
 while allQ:
  t=min(allQ);orb={tuple(sorted(g[j]for j in t))for g in G0};assert orb<=allQ;allQ-=orb;re.append((tuple(sorted((*J,*t))),len(orb)))
 return re
def cap(d,exe):
 eq=[a for j in X-set(d)for t in I[j]for a in[H[t]]];assert len(eq)==14 and all(v[0]==0 for v in eq);P=subprocess.run([exe],input=' '.join(map(str,[len(eq),*(v for r in eq for v in r)]))+'\n',text=True,check=True,capture_output=True);n,m,total,*L=map(int,P.stdout.split());assert n==len(set(L))==len(L);R=sorted(v for v in L if not v&1);assert len(R)>0;MM=[sum(1<<k for k,r in enumerate(R)if r>>i&1)for i in range(30)];axs=(1<<len(R))-1;allowed=[axs^sum0(MM[i]for i in range(30)if mask>>i&1)for mask in B];T={axs};stack=[axs];Y=set()
 while stack:
  t=stack.pop();r=sum(1<<i for i,a in enumerate(MM)if a&t);c=sum(1<<j for j,m in enumerate(B)if not r&m)
  if c and r:Y.add((r,c))
  for a in allowed:
   b=a&t
   if b and b not in T:T.add(b);stack.append(b)
 from deleted_ten_half import catalog
 AA=[(a,b)for a,b in catalog()if not b&1];T0={a for a,b in AA};T1={b for a,b in AA};A0=[a for a in T0 if not any(b!=a and b&a==b for b in T0)];A1=[a for a in T1 if not any(b!=a and b&a==b for b in T1)];assert(len(AA),len(A0),len(A1))==(484,276,224)
 ee=sorted((r,c)for r,c in Y if all(r&x for x in A1)and all(c&x for x in A0));print('universal rank10-minor restricted rectangles',d,len(Y),'->',len(ee),flush=True);return ee,len(R),R
def sum0(x):
 t=0
 for v in x:t|=v
 return t
def build(exe):
 src=getsource(calc).replace('from gamma_dd_census import er,ec,catalog,weights,E','pass').replace("catalog(d,'/tmp/ico_gam_dd_rank')","cap(d,exe)").replace('de>11*ca','de>10*ca');ctx={**globals(),'exe':exe,'E':ix};exec(src,ctx);return ctx['calc']
def ppqq():
 p=np.array([(k,l)for k,(i,j)in enumerate(ix)for l,(a,b)in enumerate(ix[:k])if i!=a and j!=b and S[i][b]!=O and S[a][j]!=O and sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0],dtype=np.int32);return p[:,0].copy(),p[:,1].copy()
def main(sh,step,m=10):
 run=build('/tmp/ico_polar_dd');pp,qq=ppqq();xs=reps();print('punctured width10, 31/32 alternative each at most 3 short circuits. X',sorted(X),'affected',sorted(J),'exclusive stabilizer masks',len(xs),'cover',sum(z for d,z in xs),'three-subsets of protected ten',flush=True)
 for i,(d,z)in enumerate(xs):
  if i%step!=sh:continue
  try:r=run(d,pp,qq,m,60);a,b=r['cost'];print('RESULT',i,d,z,r['nr'],r['ny'],a/b,'STRICT'if a>10*b else'weak',flush=True);(D/('gamma3minors_'+'_'.join(map(str,d))+'.json')).write_text(json.dumps(r,separators=(',',':'))+'\n')
  except Exception as e:print('not certified',i,d,repr(e),flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
