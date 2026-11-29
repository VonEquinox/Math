"""Nine-label, <=two-dimensional quotient oracle on both shores of the true folded residual. The raw circuit image may be any of the 75 possible outer face patterns. Every mandatory true extreme is represented, and every genuine edge-interior target needs an interior carrier or both endpoint directions. Only UNSAT with checked DRAT is a chart exclusion."""
from refined_cnf import load,O,sign,mul,sub
from pathlib import Path
from itertools import combinations
from collections import Counter
import sys,os,json,tempfile,gzip,subprocess,hashlib
h=Path(__file__).resolve().parent;ca=h.parent/'ico_mining/external/Cadical/build/cadical';DATA=json.loads((h/'folded_native_polar_cones.json').read_text())
def chartall():
 for l in(h/'folded_nine_signed_charts.dat').open():
  q=l.split();yield int(q[0]),[int(x)for x in q[6:]]
def cnf(C,side,num=True):
 B=load(True);B=B if side==0 else list(zip(*B));D=DATA[side];N=len(C);m,n=len(B),len(B[0]);P=D['surface'];E=D['extreme'];col=D['cols'];V={};F=[];ids={z:j for j,z in enumerate(P)}
 def v(*k):
  if k not in V:V[k]=len(V)+1
  return V[k]
 def add(*a):F.append(list(a))
 # Each full raw circuit has one legal physical face pattern. Avoid pattern variables except the 75 legal ones; c includes EVERY raw circuit, including unchosen and duplicate images.
 for s,A in enumerate(C):
  q=[v('loc',s,z)for z in P];add(*q)
  for i in range(m):
   c=v('in',s,i);u=[v('rowAllows',i,k)for k in range(9)if A>>k&1]
   for w in u:add(-c,w)
   add(c,*[-w for w in u])
   for z,t in zip(P,q):add(-t,c if z>>i&1 else -c)
 for j,z in enumerate(col):
  if j in E:
   a=[v('rep',j,s)for s in range(N)];add(*a)
   for s,b in enumerate(a):add(-b,v('loc',s,z))
   for b,c in combinations(a,2):add(-b,-c)
  else:
   for i in range(m):
    if z>>i&1:continue
    A=[g for g in P if z&~g==0 and not g>>i&1];add(*(v('loc',s,g)for s in range(N)for g in A))
 if num:
  pos=[(i,j)for i in range(m)for j in E if B[i][j]!=O]
  for i,j in pos:
   for s,A in enumerate(C):
    for k in range(9):
     if A>>k&1:add(-v('rep',j,s),*[-v('rowAllows',i,l)for l in range(9)if k!=l and A>>l&1],v('pri',i,j,k))
  for (i,j),(a,b)in combinations(pos,2):
   if sign(sub(mul(B[i][j],B[a][b]),mul(B[i][b],B[a][j])))<=0:continue
   for k in range(9):add(-v('pri',i,j,k),-v('pri',a,b,k))
 st=(f'p cnf {len(V)} {len(F)}\n'+''.join(' '.join(map(str,l))+' 0\n'for l in F)).encode();return st
def work(i,C,s,num,st):
 if len(C)<len(DATA[s]['extreme']):return 'count'
 d=h/'folded_nine_physical_drats';d.mkdir(exist_ok=True);tag=f'{s}_{i}_{num}';q=d/f'{tag}.gz';j=d/f'{tag}.json';fo=d/f'{tag}.status';b=cnf(C,s,num);sha=hashlib.sha256(b).hexdigest()
 with tempfile.TemporaryDirectory(prefix='ico_f9g')as tx:
  w=Path(tx);f=w/'c';p=w/'prf';f.write_bytes(b)
  if q.exists():assert json.loads(j.read_text())['sha']==sha;p.write_bytes(gzip.decompress(q.read_bytes()));code=20
  else:code=subprocess.run([ca,'-q','-t',str(st),f,p],capture_output=True).returncode
  if code==20:
   a=subprocess.run(['/tmp/ico_drattrim',f,p],capture_output=True,text=True,check=True).stdout;assert 's VERIFIED'in a
   if not q.exists():q.write_bytes(gzip.compress(p.read_bytes(),2));j.write_text(json.dumps({'sha':sha,'side':s,'chart':i})+'\n')
  n={10:'RELAXED',20:'DRAT'}.get(code,'OPEN');fo.write_text(n+' '+sha+'\n');return n
if __name__=='__main__':
 sh,mo,cap,num=map(int,sys.argv[1:]);T=Counter()
 for i,c in sorted(chartall(),key=lambda u:len(u[1])):
  for s in(0,1):
   if (2*i+s)%mo!=sh:continue
   z=work(i,c,s,num,cap);T[z]+=1;print('FOLDNINE',s,i,len(c),z,flush=True)
 print('PASS classified only explicitly certified native charts. Counts (open not exclusions):',dict(T),flush=True)
