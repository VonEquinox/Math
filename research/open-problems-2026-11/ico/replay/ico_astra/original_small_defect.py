"""Four-sections whose only possibly nonzero local residual is the antipodal pair D, with truly nonzero transverse residual there. The original two physical target rays at D are then forced and private. Every serving ray at another target lies on a signed line; its nonzero defect sign gives a necessary split of true Γ_D contact faces. No sample of a real slope."""
from gamma_dd_census import A,B,catalog,here,E as all_cells,SS
from polar_threelevel_pencils import O,Q
from positive_orbits import G,vs
from construct_ico import neg
from collections import Counter
from functools import lru_cache
from pathlib import Path
import subprocess,sys,os,json,tempfile,hashlib,gzip
h=here
@lru_cache(None)
def pre():
 D=tuple(map(int,os.environ["ICO_NATIVE_DEFECT"].split("_")));I=[j for j in range(30)if j not in D];AA=[r for j,r in enumerate(A)if j not in D];inp=' '.join(map(str,[len(AA),*(v for r in AA for v in r)]))+'\n';p=subprocess.run(['/tmp/ico_gdd_coords'],input=inp,text=True,check=True,capture_output=True);n,_,_,*t=map(int,p.stdout.split());assert len(t)==33*n;R=[]
 for i in range(n):
  m,*v=t[33*i:33*i+33];assert m==sum(1<<j for j,x in enumerate(v)if x>0)and min(v)>=0 and all(sum(x*y for x,y in zip(v,r))==0 for r in AA);R.append((m,v,sum(x*y for x,y in zip(A[D[0]],v))))
 YY,n1,_=catalog(D,'/tmp/ico_gam_dd_rank');assert n==n1;C=[set(),set()];rec=[]
 for r,c in YY:
  z=sum(1<<i for i,j in enumerate(I)if c>>j&1)
  if z.bit_count()<2:continue
  rs=[(m,v,s)for m,v,s in R if not(m&~r)];p=any(t[2]>0 for t in rs);q=any(t[2]<0 for t in rs)
  if not(p or q):continue
  assert all(not(c>>j&1)for j in D),'nonzero defect cannot vanish on all incident facets at a failed vertex'
  if p:C[0].add(z)
  if q:C[1].add(z)
  rec.append((r,z,p,q,rs))
 print('native defect D',D,'exact Γ_D rays',len(R),'counts by defect',Counter((s>0)-(s<0)for _,_,s in R),'signed possible shared true faces',len(C[0]),len(C[1]),'cardinalities',[(s,dict(Counter(z.bit_count()for z in c)))for s,c in enumerate(C)],flush=True)
 return D,I,R,rec,C
def cnf(C,b):
 C=[sorted(q)for q in C];np=len(C[0]);nn=len(C[1]);d=28;p=list(range(1,np+1));n=list(range(np+1,np+nn+1));di=list(range(np+nn+1,np+nn+d+1));vc=di[-1];F=[]
 for Y,V in zip(C,(p,n)):
  for i,c in enumerate(Y):
   for j,y in enumerate(Y[:i]):
    if c&y:F.append([-V[i],-V[j]])
 for i,c in enumerate(C[0]):
  for j,y in enumerate(C[1]):
   if(c&y).bit_count()>1:F.append([-p[i],-n[j]])
 for j,x in enumerate(di):
  for Y,V in zip(C,(p,n)):F.append([x,*[v for v,y in zip(V,Y)if y>>j&1]])
 prev=[]
 for x in p+n+di:
  cur=[]
  for j in range(min(b+1,len(prev)+1)):
   vc+=1;cur.append(vc)
   if j<len(prev):F.append([-prev[j],vc])
   if j==0:F.append([-x,vc])
   else:F.append([-prev[j-1],-x,vc])
  if len(cur)==b+1:F.append([-cur[-1]])
  prev=cur
 return F,vc
def solve(C,b,sec=120,tag='diag'):
 from folded_nine_oracle import ca
 F,vc=cnf(C,b);data=f'p cnf {vc} {len(F)}\n'+''.join(' '.join(map(str,l))+' 0\n'for l in F);sha=hashlib.sha256(data.encode()).hexdigest()
 with tempfile.TemporaryDirectory(prefix='ico_2d')as t:
  t=Path(t);c=t/'c';pf=t/'p';c.write_text(data);x=subprocess.run([ca,'-q','-t',str(sec),c,pf],capture_output=True);print('unrestricted coeff necessary capacity',b,'code',x.returncode,'n/m',vc,len(F),'sha',sha,flush=True)
  if x.returncode==20:
   rr=subprocess.run(['/tmp/ico_drattrim',c,pf],check=True,capture_output=True,text=True).stdout;assert 's VERIFIED'in rr;(h/f'original_two_defect_{tag}{b}.gz').write_bytes(gzip.compress(pf.read_bytes(),3));(h/f'original_two_defect_{tag}{b}.json').write_text(json.dumps(dict(sha=sha,vc=vc,m=len(F)))+'\n');print('PASS exact signed true-stress capacity',b,flush=True)
  return x.returncode
if __name__=='__main__':solve(pre()[-1],int(sys.argv[1]),int(sys.argv[2]))
