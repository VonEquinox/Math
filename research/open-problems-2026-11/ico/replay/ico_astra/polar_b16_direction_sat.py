"""Independent proof-producing all-noncut recheck, with NO recursion from either bipolar packer. One Boolean variable per compatible geometric cluster per sign and one direct variable per physical target. Exact sequential cardinality costs at most sixteen slots. Every true <=16 solution satisfies this weaker model."""
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor,as_completed
import subprocess,tempfile,gzip,json,sys,hashlib,os
h=Path(__file__).resolve().parent
def cnf(C):
 n=len(C);P=list(range(1,n+1));N=list(range(n+1,2*n+1));D=list(range(2*n+1,2*n+33));F=[];vc=D[-1]
 for i,c in enumerate(C):
  assert c.bit_count()>=2
  F.append([-N[i],*P[:i]])  # earliest active cluster is positive (sign interchange, no physics)
  F.append([-P[i],-N[i]])
  for j in range(i):
   d=(c&C[j]).bit_count()
   if d:F.extend([[-P[i],-P[j]],[-N[i],-N[j]]])
   if d>=2:F.extend([[-P[i],-N[j]],[-N[i],-P[j]]])
 for j,x in enumerate(D):
  ids=[i for i,v in enumerate(C)if v>>j&1];F.extend([[x,*[P[i]for i in ids]],[x,*[N[i]for i in ids]]])
 # Prefix indicators: enough to force truth of each actually attained count k; forbid count seventeen.
 last=[]
 for x in P+N+D:
  cur=[]
  for j in range(min(17,len(last)+1)):
   vc+=1;cur.append(vc)
   if j<len(last):F.append([-last[j],vc])
   if j==0:F.append([-x,vc])
   else:F.append([-last[j-1],-x,vc])
  if len(cur)==17:F.append([-cur[-1]])
  last=cur
 return f'p cnf {vc} {len(F)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in F)
def work(s):
 i,orb,C=s;dc=h/'polar_b16_slope_drat';dc.mkdir(exist_ok=True);ff=dc/f'{i}.gz'
 with tempfile.TemporaryDirectory(prefix='ico_b16s')as tmp:
  t=Path(tmp);cn=t/'c';pf=t/'p';so=cnf(C);cn.write_text(so)
  if ff.exists():pf.write_bytes(gzip.decompress(ff.read_bytes()))
  else:
   p=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','-t','1200',cn,pf],capture_output=True);assert p.returncode==20,(i,p.returncode,p.stdout[:30])
  v=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True);assert 's VERIFIED'in v.stdout
  if not ff.exists():ff.write_bytes(gzip.compress(pf.read_bytes(),compresslevel=3))
  print('PASS',i,orb,len(C),ff.stat().st_size,hashlib.sha256(so.encode()).hexdigest(),flush=True);return orb
if __name__=='__main__':
 X=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());R=[r for r in X['orbits']if r[0]not in(0,1,12)];assert len(R)==304 and sum(r[1]for r in R)==16074
 with ThreadPoolExecutor(max_workers=int(sys.argv[1])if len(sys.argv)>1 else 4)as ex:tot=sum(ex.map(work,sorted(R,key=lambda a:-len(a[2]))))
 assert tot==16074;print('PASS independent UNSAT CNF+DRAT for all 304 noncut physical orbits, all 16,074 nonsplit modular directions.',flush=True)
