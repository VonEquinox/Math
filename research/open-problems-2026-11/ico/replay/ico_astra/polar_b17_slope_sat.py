"""All actual modular projective scopes for balanced width17: same complete logic as separately audited b16, but keep SAT witnesses and UNKNOWNs, and group only LITERALLY identical allowed compatibility-mask lists, never a presumed symmetry of the outer."""
from polar_b16_direction_sat import h
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor,as_completed
import subprocess,tempfile,gzip,json,sys,hashlib,os
from collections import Counter
def cnf(C,b=17):
 n=len(C);P=list(range(1,n+1));N=list(range(n+1,2*n+1));D=list(range(2*n+1,2*n+33));F=[];vc=D[-1];ab=b
 for i,c in enumerate(C):
  assert c.bit_count()>=2;F.append([-N[i],*P[:i]]);F.append([-P[i],-N[i]])
  for j in range(i):
   d=(c&C[j]).bit_count()
   if d:F.extend([[-P[i],-P[j]],[-N[i],-N[j]]])
   if d>=2:F.extend([[-P[i],-N[j]],[-N[i],-P[j]]])
 for j,x in enumerate(D):
  ids=[i for i,v in enumerate(C)if v>>j&1];F.extend([[x,*[P[i]for i in ids]],[x,*[N[i]for i in ids]]])
 last=[]
 for x in P+N+D:
  cur=[]
  for j in range(min(ab+1,len(last)+1)):
   vc+=1;cur.append(vc)
   if j<len(last):F.append([-last[j],vc])
   if j==0:F.append([-x,vc])
   else:F.append([-last[j-1],-x,vc])
  if len(cur)==ab+1:F.append([-cur[-1]])
  last=cur
 return F,vc
def work(C,R,b,timeout):
 n=len(C);r0=R[0][0];ds=h/f'polar_b{b}_slope_status';ds.mkdir(exist_ok=True);ff=ds/f'{r0}.gz';stat=ds/f'{r0}.json';orb=sum(n for i,n in R);ids=[i for i,n in R]
 if stat.exists():
  p=json.loads(stat.read_text());assert p['ids']==ids
  if p['status']!='OPEN':print('CACHE',r0,orb,len(ids),len(C),p['status'],flush=True);return p['status'],orb
 with tempfile.TemporaryDirectory(prefix='ico_b17s')as tmp:
  t=Path(tmp);cn=t/'c';pf=t/'p';F,vc=cnf(C,b);so=f'p cnf {vc} {len(F)}\n'+''.join(' '.join(map(str,c))+' 0\n'for c in F);cn.write_text(so);proc=subprocess.run([h.parent/'ico_mining/external/Cadical/build/cadical','-q','--modelalllits','-w',str(t/'sol'),'-t',str(timeout),cn,pf],capture_output=True,text=True);st='OPEN';p={'ids':ids,'hash':hashlib.sha256(so.encode()).hexdigest(),'orbit':orb,'C':len(C)}
  if proc.returncode==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in rr;ff.write_bytes(gzip.compress(pf.read_bytes(),compresslevel=2));st='NONE'
  if proc.returncode==10:
   z={int(a)for l in ((t/'sol').read_text() if (t/'sol').exists()else proc.stdout).splitlines()if l.startswith('v ')for a in l[2:].split()if int(a)>0};assert all(any((a in z)if a>0 else(-a not in z)for a in f)for f in F);st='FOUND';p['positive']=[C[i]for i in range(n)if i+1 in z];p['negative']=[C[i]for i in range(n)if n+i+1 in z];p['direct']=[i for i in range(32)if 2*n+i+1 in z]
  p['status']=st;stat.write_text(json.dumps(p,separators=(',',':'))+'\n');print('DONE',r0,orb,len(R),len(C),st,flush=True);return st,orb
def main():
 b=int(sys.argv[1]);X=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());G={}
 for i,n,c in X['orbits']:G.setdefault(tuple(c),[]).append((i,n))
 assert len(G)==105 and sum(n for c,rr in G.items()for i,n in rr)==16105
 # Avoid long hardest split search blocking coverage of simple classes; the large cut(s) may be accepted until an exact endpoint argument.
 hot=sorted(G.items(),key=lambda z:len(z[0]));o=Counter();args=[(c,r,b,int(sys.argv[3])if len(sys.argv)>3 else 180)for c,r in hot]
 with ThreadPoolExecutor(max_workers=int(sys.argv[2])if len(sys.argv)>2 else 4)as ex:
  for f in as_completed([ex.submit(work,*a)for a in args]):
   status,n=f.result();o[status]+=n
 print('FINAL physical modular degrees',b,dict(o),flush=True)
if __name__=='__main__':main()
