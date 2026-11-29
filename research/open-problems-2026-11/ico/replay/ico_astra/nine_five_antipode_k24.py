"""Remaining 2+0 side profile: K2,4, two projected endpoints sharing an original source, and two native antipodes. Four joint metric chord equations and real eight-role budget."""
from ten_seven_three_pair_box import *
from ten_seven_role_quota import cat,weight,audit
from pathlib import Path
import inspect
def expand():
 s=inspect.getsource(allmo).replace('def allmo():','def four():').replace('len(P)<3','len(P)<4').replace('combinations(P,3)','combinations(P,4)').replace('len(T)==5270','len(T)==11115');local={};exec(s,globals(),local);return local['four']()
def go():
 D=(0,1);H=3;gp=[tuple(g[32+i]for i in range(30))for g in G];gp=[g for g in gp if {g[0],g[1]}=={0,1}];T=expand();XX=[a for a in T if all(not(H>>j&1)for p in a for j in p)];P0={canonical(a,gp)for a in XX};print('native antipodes, four directed chord pairs',len(XX),'stabilized labelled root patterns',len(P0),flush=True)
 C,L,x=prepare(D);y=[r for j,r in enumerate(A)if j not in D]
 import subprocess
 v=list(map(int,subprocess.run(['/tmp/ico_gdd_coords'],text=True,capture_output=True,check=True,input=' '.join(map(str,[len(y),*(z for rr in y for z in rr)]))).stdout.split()));rr=[]
 for i in range(v[0]):
  m,*z=v[3+33*i:36+33*i];w=sum(p*q for p,q in zip(A[0],z));rr.append((m,(w>0)-(w<0)))
 @lru_cache(None)
 def f(m):return {s for r,s in rr if not(r&m)and s}
 def mask(z):
  x=0
  for i in z:x|=B[i]
  return x
 V={};w0=Counter();out0={};fd=h/'nine_five_k24_antipode_quota';fd.mkdir(exist_ok=True)
 for p in sorted(P0):
  near,far=zip(*p);sg=f(mask(near))&f(mask(far))
  for pair in p:sg&={-s for s in f(mask(pair))}
  if not sg:w0['face']+=1;continue
  g=propose(C,L,x,T[p]);st=g[0];w0[st]+=1
  if st=='open':V[p]=1
  out0[' '.join(map(str,[j for v0 in p for j in v0]))]=[st,*(([g[1]]if st=='zero'else[])),*([[(i,str(q))for i,q in t]for t in(g[1:]if st=='contradiction'else g[2:]if st=='zero'else())])]
 (h/'nine_five_k24_boxes.json').write_text(json.dumps(out0,separators=(',',':'))+'\n');print('real K24+antipodes four joint balances',w0,flush=True)
 Ht=Counter();R=cat(D);rem=[]
 for p in V:
  F0=tuple(sorted([*D,*(i for v in p for i in v)]));Y=cat(F0);n0=sum(1<<i for i,j in p);n1=sum(1<<j for i,j in p);n=n0|n1;cs=[1<<i|1<<j for i,j in p]
  def pk(zz,c,m):return sorted({(r,b&~m)for r,b in zz if b&c==c and b&~m})
  for u,v in combinations(range(4),2):
   a,b=[j for j in range(4)if j not in(u,v)];gg=[pk(R,n0,n1|H),pk(R,n1,n0|H),pk(Y,cs[u]|cs[v],n&~(cs[u]|cs[v])),pk(Y,cs[u],n^cs[u]),pk(Y,cs[v],n^cs[v]),pk(Y,cs[a],n^cs[a]),pk(Y,cs[b],n^cs[b]),pk(Y,0,n)];M=[1,1,1,1,1,2,2,2];f0=fd/('_'.join(map(str,[*(j for v0 in p for j in v0),u,v]))+'.json')
   if f0.exists():
    vv=json.loads(f0.read_text());st=vv['status'];w=[(i,F(q))for i,q in vv['w']]
   else:w,st=weight(gg,M)
   if st=='strict':de,ca,_=audit(gg,M,w);assert de>ca
   if st=='open':rem.append((p,u,v))
   if not f0.exists():f0.write_text(json.dumps(dict(status=st,w=[(i,str(q))for i,q in w]),separators=(',',':'))+'\n')
   Ht[st]+=1
 print('PASS four-shared-chord role budgets',Ht,'remaining',rem,flush=True)
if __name__=='__main__':go()
