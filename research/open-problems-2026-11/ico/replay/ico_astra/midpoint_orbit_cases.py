"""Endpoint color orbits in exact rank-two necessary support formulation. Produces branch metadata and persistent verified proofs."""
from even_rank_two_sat import *
from even_rank_one import road,vc
from even_common_exception import perm_axes
import subprocess as sp,gzip,shutil,hashlib,json,os
def run(side,kind,secs,ip=None,verify=True):
 qloc=here/'midpoint_cases';qloc.mkdir(exist_ok=True);P=[road,vc][side];per=perm_axes(P,side);base='/tmp/ico_even%d_%d.cnf'%(side,kind);raw=Path(base).read_bytes();h,f=raw.split(b'\n',1);oldn,oldc=map(int,h.split()[2:]);w=11;N=62*w+len(E)*w
 c=lambda i,x:N+1+i*kind+x;t=lambda l,s:N+1+len(P)*kind+l*kind+s
 # kind1: mark one actually missing axis p and one never-missing axis q outside its class.
 # kind2: name one axis in each of the two actually nonempty disjoint classes; interchange labels on these classes freely.
 pool={(i,j)for i in range(len(P))for j in range(len(P))if i!=j};R=[]
 while pool:
  rep=min(pool);i,j=rep;orb={(g[i],g[j])for g in per}
  if kind==2:orb|={(b,a)for a,b in list(orb)}
  R.append((rep,len(orb)));pool-=orb
 assert sum(k for _,k in R)==len(P)*(len(P)-1);print('branches',side,kind,R,flush=True)
 cod='A' if side==0 else 'C'
 for idx,((ia,ib),osize)in enumerate(R):
  if ip is not None and idx!=ip:continue
  key=f'{cod}_r2_h{kind}_o{idx}';fn=qloc/(key+'.json')
  if fn.exists() and json.loads(fn.read_text())['status']=='verified':continue
  extra=[(c(ia,0),),((1 if kind==2 else -1)*c(ib,kind-1),)]
  # At least 2 or 3 labels on given shore miss some axis, by exact weighted certificate midpoint_mixed_exact.json.
  # Protect all complements of size 1(A) or 2(C) via disjunction of an outside type tag.
  lb=2 if side==0 else 3
  for exc in combinations(range(11),lb-1):extra.append(tuple(t(l,s)for l in range(11)if l not in exc for s in range(kind)))
  # At least two **vertices** missed by some single label. For vertex side enforce at least one endpoint class has ≥2 axes; follows integer five-orbit bound even_size_duals.json.
  if side==1:
   # Equivalent to union of marked endpoint axes size≥2 for h1 (h2 automatically contains at least 2, not necessarily one≥2); only do h1 here.
   if kind==1:extra.append(tuple(c(i,0)for i in range(len(P))if i!=ia))
  path='/tmp/ico_'+key+'.cnf';proof='/tmp/ico_'+key+'.drat';txt=f'p cnf {oldn} {oldc+len(extra)}\n'.encode()+f+b''.join((' '.join(map(str,r))+' 0\n').encode()for r in extra);Path(path).write_bytes(txt);dl={'rep':[ia,ib],'orbitsize':osize,'shape':key,'sha256':hashlib.sha256(txt).hexdigest(),'status':'timeout'};sol=here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical'
  cmd=[str(sol),'--modelalllits','-t',str(secs),path];res=sp.run(cmd+([proof]if verify else[]),capture_output=True)
  if res.returncode==20:
   dl['status']='unsat-awaiting-replay'
   if verify:
    ver=sp.run(['/tmp/drat-trim',path,proof],capture_output=True);assert b's VERIFIED' in ver.stdout;dl['status']='verified';(qloc/(key+'.verify')).write_bytes(ver.stdout)
    with open(proof,'rb')as a,gzip.open(qloc/(key+'.drat.gz'),'wb',compresslevel=5)as b:shutil.copyfileobj(a,b)
  if res.returncode==10:
   pp={int(x)for l in res.stdout.decode().splitlines()if l.startswith('v ')for x in l[2:].split()if int(x)>0};dl.update(status='weak-sat',rectangles=[(sum(1<<i for i in range(32)if 1+i*11+l in pp),sum(1<<j for j in range(30)if 1+(32+j)*11+l in pp))for l in range(11)])
  fn.write_text(json.dumps(dl)+'\n');Path(path).unlink(missing_ok=True);Path(proof).unlink(missing_ok=True);print('branch',key,dl['status'],flush=True)
if __name__=='__main__':run(int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])if len(sys.argv)>4 and sys.argv[4]!='all'else None,'--no-proof'not in sys.argv)
