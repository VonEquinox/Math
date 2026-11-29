"""Joint Cartesian-branch certificate for conservative three-sheet options. A whole product node is discarded only when even the greatest union of all its marked coverage and the least universal missed-minor set force four outside posterior-incompatible cells (three exterior slots). Few or zero expensive direct-sheet exact cones are needed; Γ_K remains the whole eligible exterior cone."""
import inspect
import polar_2L3_direct_relax as z
from polar_2L3_direct_relax import *
from functools import reduce
from operator import and_,or_

def verify_node(opt,LB,E,K,real,possible,q):
 N=len(E);ik=sum(1<<j for j in K);full=(1<<N)-1;R=outrect(K);by=[0]*N;missing=[0]*len(H);ar=(1<<len(R))-1
 for idx,(r,c)in enumerate(R):
  bit=1<<idx;c&=~ik
  for k,(i,j)in enumerate(E):
   if r>>i&c>>j&1:by[k]|=bit
  for k in bits(miss(r,c)):missing[k]|=bit
 @lru_cache(None)
 def allowed(d):return ar^reduce(or_,(missing[k]for k in bits(d)),0)
 @lru_cache(None)
 def rad(i,j):
  a,b=E[i];c,d=E[j];return sign(sub(mul((q,0),mul(S[a][d],S[c][b])),mul(LB[i],LB[j])))<0
 def witness(pp,bx):
  pp.sort(key=lambda t:bx[t].bit_count())
  def cl(z,n):
   if n==1:return z[:1]or None
   for k,e in enumerate(z):
    if len(z)-k<n:return None
    a=cl([f for f in z[k+1:]if not(bx[e]&bx[f])or rad(min(e,f),max(e,f))],n-1)
    if a:return [e]+a
   return None
  return cl(pp,q+1)
 st=Counter();left=[];wit=[]
 # Cache modest inclusion certificates (actual marked union ≤ M, actual missed-set ≥ D). Column masks appear with very high redundancy.
 def check(parts):
  st['nodes']+=1
  dead=real;ls=[]
  for v in parts:
   d=reduce(and_,(w for _,w in v));
   if dead&d:st['intrinsic_group_overlap']+=1;return
   dead|=d;ls.append(d)
  opt1=[tuple((m,d)for m,d in v if not(d&(dead^dx)))for v,dx in zip(parts,ls)]
  if any(not p for p in opt1):st['consistency']+=1;return
  if any(len(p)<len(v)for p,v in zip(opt1,parts)):return check(opt1)
  need=full&~reduce(or_,(m for v in parts for m,d in v),possible);az=allowed(dead)
  # Old incomparable support or numeric edge witness is safe under a *smaller* subsequent admissible outside rectangle family. Avoid whole coverage tests at hundreds of nodes.
  for wm,da in wit[-80:]:
   if not(wm&~need)and not(da&~dead):st['verified_reused_clique']+=1;return
  if not az:st['no_external']+=1;return
  pp=list(bits(need));bx={i:by[i]&az for i in pp}
  if any(not x for x in bx.values()):st['forced_cell_absent']+=1;return
  ww=witness(pp,bx)
  if ww:
   wit.append((sum(1<<i for i in ww),dead));st['verified_joint_clique']+=1;return
  i=max(range(len(parts)),key=lambda i:len(parts[i]));v=parts[i]
  if len(v)==1:st['unresolved']+=1;left.append([str(need),str(dead)]);return
  uu=[x for x,d in v];dd=[d for x,d in v];a0=reduce(or_,uu)^reduce(and_,uu);b0=reduce(or_,dd)^reduce(and_,dd)
  # Choose a broad balanced separation; the priority subset gets an additional physically compulsory positive or minor constraint.
  sep=None;best=0;nn=len(v)
  for mode,ls,T in [(0,uu,a0),(1,dd,b0)]:
   for e in list(bits(T))[:65]:
    bit=1<<e;ct=sum(bool(x&bit)for x in ls);bal=min(ct,nn-ct)
    if bal>best:best=bal;sep=(mode,bit)
    if 2*best==nn:break
  if sep:
   j,b=sep;u1=tuple(x for x in v if x[j]&b);u2=tuple(x for x in v if not(x[j]&b))
  else:u1,u2=v[:nn//2],v[nn//2:]
  assert u1 and u2;lx=parts[:];lx[i]=u1;check(lx);lx[i]=u2;check(lx)
  if st['nodes']%20000==0:print('hierarchical verified nodes',st,'unfrozen endpoints',len(left),flush=True)
 check(list(map(tuple,opt)));return st,left
ns=dict(vars(a));ns['sheets']=loose;ns['verify_node']=verify_node
src=inspect.getsource(a.go);s=src.index('states={(possible,real)}');src=src[:s]+'''return verify_node(opt,LB,E,K,real,possible,q)\n''';exec(src,ns)
if __name__=='__main__':
 mode='SSS';ix=int(sys.argv[1]);A=json.loads((h/f'polar_r2_2l3_{mode}_5.json').read_text());K,sz,n,z,rel=A[ix];raw=[]
 for p,m in rel:
  print('BEGIN',K,p,flush=True);st,v=ns['go'](tuple(K),tuple(p),mode);print('RESULT',K,p,dict(st),'OPEN',len(v),flush=True);raw.append([K,p,m,dict(st),v]);(h/f'polar_hier_2L3_SSS_{ix}.json').write_text(json.dumps(raw,separators=(',',':'))+'\n')
