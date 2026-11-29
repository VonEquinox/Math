"""At rank 2, four source slots on the common line force exactly one exterior opposite pair, twelve exterior circuits, two exceptional physical blocks and a contracted virtual fifth line slot touching at least two other failed pentavalent targets. Check both cyclic enumeration methods, then incompatible defect/two-target faces exactly."""
from polar_rankone_four_line import pre,S,O,ref,ker,h,G,sign,sumq,mul,reps
from polar_partial_gamma import info
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
import json,sys

def enumerate1():
 from six_failure_plane import seq
 stat=Counter()
 for m in range(4,8):
  for z in seq(7,m):
   if max(a+b for a,b in z)>2:continue
   p=sum(a*b for a,b in z);t=sum(z[i][0]*z[j][1]*z[k][0]+z[i][1]*z[j][0]*z[k][1]for i,j,k in combinations(range(m),3));stat[m,p,t]+=1
 return stat

def enumerate2():
 # independent: cyclic sequence of projective representatives from the integral rays (1,i), with repetitions and signs. Opposite pairs via zero determinant+negative dot, positive triangles by three determinants of uniform strict sign.
 stat=Counter()
 for m in range(4,8):
  for du in combinations(range(m),7-m):
   op=[((-1,), (1,)) if i not in du else ((-1,-1),(-1,1),(1,1))for i in range(m)]
   for ss in product(*op):
    dirs=[(s,s*(i+1))for i,x in enumerate(ss)for s in x];d=lambda v,w:v[0]*w[1]-v[1]*w[0];p=sum(d(v,w)==0 and v[0]*w[0]<0 for v,w in combinations(dirs,2));a=0
    for v,w,u in combinations(dirs,3):
     e=(d(v,w),d(w,u),d(u,v));a+= min(e)>0 or max(e)<0
    stat[m,p,a]+=1
 return stat

def main():
 c=enumerate1();assert c==enumerate2();ad={k for k in c if k[1]+k[2]>=12 and k[1]};assert ad=={(6,1,11)};print('PASS two independent complete planar oriented lists,',sum(c.values()),'charts; >=12 circuits with any opposite pair only',ad,'raw chart count',c[6,1,11],flush=True)
 if '--only-geometry'in sys.argv:return
 _,A,_,I=info();_,_,rs,R=pre([]);allr=(1<<30)-1;H0=ker(A);unit=[[((1,0)if i==k else O)for k in range(30)]for i in range(30)];C=[sum(1<<k for k in range(30)if S[k][j]!=O)for j in range(32)];ans=[];N=Counter()
 for D,orb in reps(2):
  keep=set(t for j in I if j not in D for t in I[j]);HD=ker([r for i,r in enumerate(A)if i in keep]);assert 10<=len(HD)<=11;hd=list(zip(*HD));h0=list(zip(*H0));G0=[g for g in G if {g[j]for j in D}==set(D)];fs=set(combinations(sorted(set(I)-set(D)),2));fs={tuple(sorted(v))for v in fs};ct=Counter();rowlist=[]
  @lru_cache(None)
  def delta(r):
   z=[i for i in range(30)if not(r>>i&1)];return len(HD)-len(ref([hd[i]for i in z])[0])-(len(H0)-len(ref([h0[i]for i in z])[0]))
  while fs:
   f=min(fs);o={tuple(sorted(g[j]for j in f))for g in G0};assert o<=fs;fs-=o;common=C[f[0]]&C[f[1]];r=0
   for m in rs:
    if not(m&~common):r|=m
   d=delta(r);ct[d]+=len(o);N[d]+=len(o)*orb;rowlist.append([f,len(o),r,d]);
  print('two true line-generated exceptional positions',D,'with two different nonline-supported true failure targets: physical pair choices by common-face defect dimension',dict(ct),'H3 stabilizer',len(G0),flush=True);ans.append([D,orb,rowlist])
 (h/'polar_ranktwo_fourline_exceptional.json').write_text(json.dumps(ans,separators=(',',':'))+'\n');print('PASS support-positivity-preserving split into balanced virtual label and nonbalanced opposite sheets: exact physical remaining pairs',dict(N),flush=True)
if __name__=='__main__':main()
