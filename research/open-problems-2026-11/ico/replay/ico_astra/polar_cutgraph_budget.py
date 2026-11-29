"""Enumerate all real canonical endpoints missing at width b on a fixed cut slope, group by a verified physical H3 stabilizer acting on actual golden rays (not just on abstract graph). The 30 physical inequalities evaluated on all retained endpoints plus original target rays incident to missing endpoints form a simultaneous necessary lower-bound matrix in every outer of width eleven, regardless of which other points are used."""
from polar_balanced_cut_graph import *
from positive_orbits import G
from polar_w16_targets import h,Q,fac,ca
from refined_cnf import encode
from itertools import combinations
from functools import lru_cache
from fractions import Fraction
import gzip,tempfile,hashlib,subprocess,sys
def nrm(v):
 p=next(x for x in v if x!=O);return tuple(div(x,p)for x in v)
@lru_cache(None)
def inf(k):
 x=json.loads((h/f'polar_cutgraph_{k}.json').read_text());V=[[tuple(map(Q,z))for z in u]for u in x['heights']];E=x['edges'];N=len(V);inc=[sum(1<<j for j,t in enumerate(E)if i in t)for i in range(N)];norm={nrm(v):i for i,v in enumerate(V)};perm=[]
 for g in G:
  assert all(S[g[32+i]][g[j]]==S[i][j]for i in range(30)for j in range(32));M=[]
  for v in V:
   u=[O]*30
   for i,z in enumerate(v):u[g[32+i]]=z
   a=norm.get(nrm(u))
   if a is None:break
   M.append(a)
  if len(M)!=N:continue
  assert len(set(M))==N
  for j,(p,q)in enumerate(E):assert set(E[g[j]])=={M[p],M[q]}
  perm.append(M)
 assert len(perm)==({2:8,3:12}[k]);return V,E,inc,perm
def act(m,p):return sum(1<<p[i]for i in range(len(p))if m>>i&1)
def budget(k,b,exp=False):
 V,E,inc,perm=inf(k);N=len(V);ed=[0]
 for m in range(1,1<<N):ed.append(ed[m&(m-1)]|inc[(m&-m).bit_length()-1])
 legal={r for r in range(1<<N)if N-r.bit_count()+ed[r].bit_count()<=b};maximal={a for a in legal if all(a==z or a&~z for z in legal)};P=set(legal);cases=[];mx=[];mr=set(maximal)
 while P:
  r=min(P);o={act(r,g)for g in perm};assert o<=P;P-=o;cases.append((r,len(o),N-r.bit_count()+ed[r].bit_count()))
 while mr:
  r=min(mr);o={act(r,g)for g in perm};assert o<=mr;mr-=o;mx.append((r,len(o),N-r.bit_count()+ed[r].bit_count()))
 if exp:print('cut',k,'budget',b,'total eligible omitted sets',len(legal),'actual H3-orbits',len(cases),'maximal',len(maximal),'actual H3-orbits',len(mx),'maximal (rep,orbit,cost)',mx,flush=True)
 return cases,mx
def target(k,r):
 V,E,inc,perm=inf(k);J=[j for j,e in enumerate(E)if any(r>>u&1 for u in e)];X=[v for i,v in enumerate(V)if not(r>>i&1)]+[[s[j]for s in S]for j in J];return list(map(list,zip(*X)))
def generate(k,r,b,time,method=0):
 B=target(k,r);J=[(i,j)for i,rr in enumerate(B)for j,v in enumerate(rr)if v!=O];ej=[[q for q,(s,t)in enumerate(J[:j])if B[i][t]==O or B[s][a]==O]for j,(i,a)in enumerate(J)];txt=str(len(J))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(ej));cmd=subprocess.run(['/tmp/ico_gfool2','12','7500000'],input=txt,text=True,capture_output=True,check=True).stdout.split();A=[J[int(i)]for i in cmd[3:]];assert all(B[i][b0]==O or B[a][j]==O for(i,j),(a,b0)in combinations(A,2));kk=f'{k}_{r}';p0=h/'polar_cut_endpoint_drat';p0.mkdir(exist_ok=True);ff=p0/(kk+'.gz');mf=p0/(kk+'.json')
 with tempfile.TemporaryDirectory(prefix='ico_b17end')as tmp:
  t=Path(tmp);cn=t/'c';pf=t/'p';encode(B,11,cn,A,True,True,False);sha=hashlib.sha256(cn.read_bytes()).hexdigest()
  if ff.exists():pf.write_bytes(gzip.decompress(ff.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t',str(time),cn,pf],capture_output=True).returncode
  if code==20:
   rr=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in rr
   if not ff.exists():ff.write_bytes(gzip.compress(pf.read_bytes(),3))
  m={'k':k,'r':r,'code':code,'h':sha,'widthlen':len(B[0]),'anc':A,'bytes':ff.stat().st_size if ff.exists()else 0};mf.write_text(json.dumps(m)+'\n');print('endpoint',k,r,'cut graph at budget',b,'cert status',code,'rows cols',len(B),len(B[0]),flush=True);return code
if __name__=='__main__':
 from concurrent.futures import ThreadPoolExecutor
 b=int(sys.argv[1]);C=[]
 for k in(2,3):
  cases,mx=budget(k,b,True);C+= [(k,r)for r,n,co in mx]
 if '--go'in sys.argv:
  with ThreadPoolExecutor(max_workers=3)as pool:o=list(pool.map(lambda t:generate(*t,b,600),C))
  print('all maximal fixed-cut envelope proof status',list(zip(C,o)),flush=True)
