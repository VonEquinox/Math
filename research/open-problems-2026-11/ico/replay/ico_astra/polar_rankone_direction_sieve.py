"""Finite-field supersets for the common residual direction in all genuinely rank-one lifts; no reduction of unknown real geometry is assumed. Real feasibility forces vanishing of maximal minors of the stacked exact rational-golden annihilators, hence a modular nonzero vector simultaneous for all genuine off-plane faces."""
from polar_dd_audit import S,A,H,I,B,equations,dd,here
from gale_full_vertex_space import ref,ker
from refined_cnf import O,sign
from construct_ico import add,mul,neg
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from itertools import product
from math import lcm,gcd
import numpy as np,sys,subprocess,json
def raw(D):
 eq=equations(D,H,A,I);inp=' '.join(map(str,[len(eq),*(v for r in eq for v in r)]))+'\n';ls=subprocess.run(['/tmp/ico_polar_dd','vectors'],input=inp,text=True,capture_output=True,check=True).stdout.splitlines();n,_,_,*mask=map(int,ls[0].split());Y,N=dd(D,'/tmp/ico_polar_dd');assert n==N;V=[];ids=[q for j in D for q in I[j]]
 for i,l in enumerate(ls[1:]):
  t=l.split();assert int(t[0])==mask[i];x=[tuple(map(F,t[1+2*a:3+2*a]))for a in range(30)];v=[]
  for ix in ids:
   a=b=0
   for h,q in zip(A[ix],x):
    if h!=O and q!=O:u,w=mul(h,q);a+=u;b+=w
   v.append((a,b))
  V.append(v)
 p=ref(V)[0];rr=[tuple(r[i]for i in p)for r in V];return sorted(Y),mask,rr,len(p)
def direction(D,p=5,phi=3):
 Y,mask,V,d=raw(D);assert d<=5
 dr=[]
 for i in range(d):
  dr.extend((0,)*i+(1,)+u for u in product(range(p),repeat=d-i-1))
 Fld=np.array(dr,dtype=np.int64);cache={};normcache={};U=(1<<32)-1;Dmask=sum(1<<j for j in D);rb=[]
 @lru_cache(None)
 def span(A,r):
  if not any(v!=O for v in r):return A
  piv,z=ref(list(A)+[r]);return tuple(tuple(x)for x in z[:len(piv)])
 @lru_cache(None)
 def tests(A0):
  rr=len(A0)
  if not rr:return 0
  if rr==d:return (1<<len(dr))-1
  # Annihilator vectors are exact; reduce primitive integer Z[phi] multiples, potentially weakening the test but never strengthening it.
  AA=ker(A0);assert len(AA)==d-rr;cs=[]
  for w in AA:
   de=lcm(*(x.denominator for arr in w for x in arr));vq=[int(v*de)for a,b in w for v in (a,b)];g=gcd(*vq);assert g>0;vq=[x//g for x in vq];cs.append([(vq[2*i]+phi*vq[2*i+1])%p for i in range(d)])
  out=np.all((Fld@np.asarray(cs,dtype=np.int64).T)%p==0,axis=1);return int.from_bytes(np.packbits(out,bitorder='little').tobytes(),'little')
 for r,c in Y:
  if not(c&~Dmask):continue
  if r not in cache:
   sp=()
   for m,v in zip(mask,V):
    if not (m&~r):sp=span(sp,v)
   cache[r]=sp
  g=tests(cache[r])
  if g:rb.append([r,c&~Dmask,g])
 hist=Counter();accept=[]
 for k,v in enumerate(dr):
  f=tuple(i for i,(r,c,q)in enumerate(rb)if q>>k&1);hist[len(f)]+=1;accept.append(f)
 Fg={u:j for j,u in enumerate(sorted(set(accept),key=lambda a:(-len(a),a)))};maximal=[]
 for a in Fg:
  s=set(a)
  if not any(s.issubset(b)for _,b in maximal):maximal.append((a,s))
 z={'D':D,'prime':p,'phi':phi,'residual_dims':d,'faces':[(r,c)for r,c,q in rb],'all_projective_candidates':len(dr),'maximal':[list(a)for a,s in maximal],'allrows':len(Y),'hist':dict(hist)};f=here/('polar_rankone_mod_'+('_'.join(map(str,D)))+f'_p{p}r{phi}.json');f.write_text(json.dumps(z,separators=(',',':'))+'\n')
 print('PASS common-rank-one finite-field outer support families',D,'height rays',len(V),'physical YD',len(Y),'residue dimension',d,'F',p,'slope count',len(dr),'possible off-plane face pool',len(rb),'distinct admitted families',len(Fg),'maximal',len(maximal),'face counts range',min(hist),max(hist),'rank of raw face spaces',Counter(map(len,cache.values())),flush=True);return z
if __name__=='__main__':direction(tuple(map(int,sys.argv[1:5])),*map(int,sys.argv[5:]))
