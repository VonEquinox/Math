"""Complete four-pair, three contracted true defects, eleven total true original rows; overlapping pair of folded coordinates potentially sharing c. Four-source numerical box and per-role Gamma_(D+8), no hidden simplicity."""
from nine_five_antipode_k24 import *
from native_three_defect_orbits import get
from functools import lru_cache
from itertools import combinations
def roots(D,T,GP):
 dm=sum(1<<i for i in D);gs=[g for g in GP if set(D)=={g[i]for i in D}];XX=[p for p in T if all(not(dm>>j&1)for v in p for j in v)];return {canonical(p,gs)for p in XX}
def signface(D,rev=False):
 import subprocess
 v0=[A[j]for j in(range(29,-1,-1)if rev else range(30))if j not in D];v=list(map(int,subprocess.run(['/tmp/ico_gdd_coords'],text=True,capture_output=True,check=True,input=' '.join(map(str,[len(v0),*(a for rr in v0 for a in rr)]))).stdout.split()));R=[]
 for i in range(v[0]):
  m,*z=v[3+33*i:36+33*i];w=[sum(a*b for a,b in zip(A[j],z))for j in D];sg=(w[0]>0)-(w[0]<0)
  if sg:assert all(w);R.append((m,sg))
 @lru_cache(None)
 def f(mm):return {sg for m,sg in R if not(m&mm)}
 return f
def zero(js):
 m=0
 for i in js:m|=B[i]
 return m
def pack(g):
 k=g[0];return[k,*(([g[1]]if k=='zero'else[])),*([[(i,str(q))for i,q in t]for t in(g[1:]if k=='contradiction'else g[2:]if k=='zero'else())])]
def menus(D,P,near,far,shared):
 I=tuple(sorted([*D,*near,*far]));Y=cat(I);R=cat(D);n0=sum(1<<i for i in near);n1=sum(1<<j for j in far);nm=n0|n1;dm=sum(1<<j for j in D);C=[sum(1<<i for i in p)for p in P];u,v=shared;a,b=[i for i in range(4)if i not in shared]
 def pk(zz,m,k):return sorted({(r,b&~k)for r,b in zz if b&m==m and b&~k})
 return [pk(R,n0,n1|dm),pk(R,n1,n0|dm),pk(Y,C[u]|C[v],nm^(C[u]|C[v])),pk(Y,C[u],nm^C[u]),pk(Y,C[v],nm^C[v]),pk(Y,C[a],nm^C[a]),pk(Y,C[b],nm^C[b]),pk(Y,0,nm)]
def run():
 T=expand();GP=[tuple(g[32+i]for i in range(30))for g in G];out={};V=[];C0=Counter();M=[1,1,1,1,1,2,2,2];Z={}
 for D,n in get():
  pp=roots(D,T,GP);f=signface(D);C,L,x=prepare(D);ct=Counter()
  for p in sorted(pp):
   n0,n1=zip(*p);sg=f(zero(n0))&f(zero(n1))
   for e in p:sg&={-s for s in f(zero(e))}
   if not sg:ct['face']+=1;continue
   v=propose(C,L,x,T[p]);k=' '.join(map(str,[*D,*(j for a in p for j in a)]));out[k]=pack(v);ct[v[0]]+=1
   if v[0]=='open':V.append((D,p))
  print('full K24 + three true defects',D,'charts',len(pp),'exact boxes',ct,flush=True);C0.update(ct)
 (h/'nine_five_k24_d3_boxes.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('total common eight-height mark native models',C0,flush=True);fd=h/'nine_five_k24_d3_quota';fd.mkdir(exist_ok=True);ct=Counter()
 for it,(D,P)in enumerate(V):
  n0,n1=zip(*P)
  for u,v in combinations(range(4),2):
   gg=menus(D,P,n0,n1,(u,v));f=fd/('_'.join(map(str,[*D,*(j for a in P for j in a),u,v]))+'.json')
   if f.exists():
    rec=json.loads(f.read_text());st=rec['status'];w=[(i,F(a))for i,a in rec['w']]
   else:w,st=weight(gg,M)
   if st=='strict':a,b,_=audit(gg,M,w);assert a>b
   if not f.exists():f.write_text(json.dumps(dict(status=st,w=[(i,str(q))for i,q in w]),separators=(',',':'))+'\n')
   ct[st]+=1
  if it%30==0:print('four true full pairs and three native off-axis labels specialized quotas',it,ct,flush=True)
 print('PASS complete golden K24 three-defect real and label-specific role audit',ct,flush=True)
if __name__=='__main__':run()
