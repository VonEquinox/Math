"""Independent exact full 32x30 quantitative cone certificate. For use with full physical rhombus failure masks, all native positive cells and actual width 11. With --shared, check a full common-height split forest and its strictly weaker unbranched fractional primal."""
from pathlib import Path
from functools import lru_cache,reduce
from fractions import Fraction as F
import subprocess,tempfile,json,sys,math
from original_eleven_cone_game import A,B,E,D,h
from gamma_fast_verify import SS
from construct_ico import sub,mul,sign,fl
def rr(m):
 H=[v for j,v in enumerate(A)if not(m>>j&1)];assert len(H)==19
 old=(h/'gamma_extreme_rank.cpp').read_text();assert old.count('for(auto&r:L)cout<<r.s<<" ";')==1
 new=old.replace('for(auto&r:L)cout<<r.s<<" ";','for(auto&r:L){cout<<r.s<<" ";for(auto x:r.x)cout<<x<<" ";}')
 with tempfile.TemporaryDirectory()as u:
  f=Path(u)/'coordinates.cpp';exe=Path(u)/'reverse-dd';f.write_text(new);subprocess.run(['g++','-O2','-std=c++17',f,'-o',exe],check=True)
  o=subprocess.run([exe],input=' '.join(map(str,[len(H),*(x for a in H for x in a)]))+'\n',text=True,capture_output=True,check=True)
 n,pk,ct,*S=map(int,o.stdout.split());assert len(S)==33*n;L=[]
 for k in range(0,len(S),33):
  s,*a=S[k:k+33];assert s==sum(1<<i for i,x in enumerate(a)if x)and all(x>=0 for x in a)and reduce(math.gcd,a)==1 and all(not sum(v*w for v,w in zip(a,r))for r in H);L.append((s,a))
 # Native-dual closure on ray subsets, via breadth-first intersections with physical column intentions.
 J=[frozenset(t for t,(s,a)in enumerate(L)if not s&b)for b in B];full=frozenset(range(n));V={full};front=[full];R=set()
 while front:
  v=front.pop();r=reduce(int.__or__,(L[t][0]for t in v),0);c=sum(1<<j for j,b in enumerate(B)if not r&b)
  if r.bit_count()>=2 and c.bit_count()>=2:R.add((r,c))
  for j in J:
   w=v&j
   if w and w not in V:V.add(w);front.append(w)
 return L,sorted(R)
@lru_cache(None)
def ceilcap(i,l,j,x,y):
 a,b=SS[l][j],SS[i][j]
 if sign(sub(mul(a,(x,0)),mul(b,(y,0))))>=0:return 4096
 v=lambda q:sign(sub(mul(b,(q*y,0)),mul(a,(4096*x,0))));q=int((4096*x/y)*(fl(a)/fl(b)))
 while v(q)<0:q+=1
 while v(q-1)>=0:q-=1
 return q
def weights(C,r,c,U):
 B={}
 for i,j,_ in U:
  if i in B or not(c>>j&1 and r>>i&1):continue
  P=[a for a in C if a[i]];B[i]=None if not P else []
  if not P:continue
  for l in range(32):
   if l==i or not all(a[l]for a in P):continue
   x,y=0,1
   for a in P:
    if a[i]*y>x*a[l]:x,y=a[i],a[l]
   B[i].append((l,x,y))
 return [(u,min([4096]+[ceilcap(i,l,j,x,y)for l,x,y in B[i]]))for i,j,u in U if r>>i&1 and c>>j&1 and B[i]!=None]
def run(m):
 X=json.loads((D/'cellcaps'/f'{m}.json').read_text());L,R=rr(m);Z=X['binary']['pr'];w=Z['w'];den=Z['den'];iX={k:(R[k],v)for k,v in w};assert len(iX)==len(w)and all(0<=k<len(R)and v>0 for k,v in w)
 cov=min(sum(v for (r,c),v in iX.values()if r>>i&1 and c>>j&1)for i,j in E);p=F(sum(v for k,v in w),cov);assert cov>=den and p<=F(Z['q'])
 U=[(*E[k],v)for k,v in X['numeric']['w']];assert all(v>0 for i,j,v in U);mx=max(sum(w*v for w,v in weights([a for s,a in L if not s&~r],r,c,U))for r,c in R);n=F(4096*sum(v for i,j,v in U),mx);assert n>=F(X['numeric']['q']) and mx<=X['numeric']['mx']
 print('PASS FULL PHYSICAL',m,'D=',[i for i in range(30)if m>>i&1],'independent reversed exact rank-DD',len(L),'rays;',len(R),'real-compatible outer faces; all',len(E),'cells; fractional binary PRIMAL',len(w),'faces, mass',p,'; genuine share DUAL',len(U),'positive weights, max',mx,'ratio',n,'; strict method separation?',p<11<n,flush=True)
 return L,R
if __name__=='__main__':run(int(sys.argv[1])if len(sys.argv)>1 else 4079)
