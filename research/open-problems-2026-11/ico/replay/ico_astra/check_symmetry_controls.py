"""Independent SAT positive controls: feed explicit width-12 zonotope factor supports back to each orbit encoding.
Also independently check all 960 numerical summation identities and the induced cycle types.
"""
from equivariant_cnf import *
from residual_screen import div
from construct_ico import U,neg,add,dot,product
import subprocess as sp

def plus(v):return v if sign(v)>=0 else neg(v)
def sumq(q):
 s=O
 for a in q:s=add(s,a)
 return s

def explicit():
 gen=[]
 for g in ((O,(0,1),U),(O,(0,-1),U)):gen.extend(g[i:]+g[:i] for i in range(3))
 h=(4,8);si={tuple(sumq(mul((s,0),g[i]) for s,g in zip(sg,gen)) for i in range(3)):sg for sg in product((-1,1),repeat=6)}
 S=load(False); sig=[si[tuple(div(mul(h,x),F[f][1]) for x in F[f][0])] for f in fs];prods=[]
 for a,g in enumerate(gen):
  for s in (-1,1):
   u=[div(F[f][1],h) if sg[a]==s else O for f,sg in zip(fs,sig)];v=[sub(plus(dot(g,p)),mul((s,0),dot(g,p))) for p in vs];prods.append((u,v))
 assert all(sign(w)>=0 for a,b in prods for w in a+b)
 assert all(sumq(mul(a[i],b[j]) for a,b in prods)==x for i,r in enumerate(S) for j,x in enumerate(r))
 pos=[sum(1<<j for j,v in enumerate(r) if v!=O) for r in S];choices=[]
 for a,b in prods:
  B=sum(1<<j for j,x in enumerate(b) if x!=O);A=sum(1<<i for i,v in enumerate(pos) if v&B==B);B=(1<<30)-1
  for i in range(32):
   if A>>i&1:B&=pos[i]
  choices.append((A,B))
 assert len(set(choices))==12;return choices

def control(name):
 rect=explicit();g,p=groupelt(name);val=lambda x:tuple(bool(x>>i&1) for i in range(32));actmask=lambda a,gg:sum(1<<x for i,x in enumerate(gg) if a>>i&1)
 seq={i:rect.index((actmask(a,g[:32]),actmask(b,g[32:]))) for i,(a,b) in enumerate(rect)};used=set();small=[];fix=[]
 for i in range(12):
  if i in used:continue
  orb=[];x=i
  while x not in used:orb.append(x);used.add(x);x=seq[x]
  if len(orb)==1:fix+=orb;continue
  assert len(orb)==p;q=min(range(p),key=lambda j:val(rect[orb[j]][0]));small.append(orb[q:]+orb[:q]);
 small.sort(key=lambda o:val(rect[o[0]][0]));fix.sort(key=lambda x:val(rect[x][0]));perm=[x for o in small for x in o]+fix;assert sorted(perm)==list(range(12));ordered=[rect[i] for i in perm];path=f'/tmp/ico_control_{name}.cnf';N,cache=make(name,len(small),path,True,12)
 # All r,c choices fixed by this explicit geometric factorization; auxiliary variables still free.
 units={}
 for i in range(32):
  for l,(a,b) in enumerate(ordered):
   x=cache['r',i,l]; v=bool(a>>i&1);assert units.get(x,v)==v;units[x]=v
 for j in range(30):
  for l,(a,b) in enumerate(ordered):
   x=cache['c',j,l];v=bool(b>>j&1);assert units.get(x,v)==v;units[x]=v
 c=Path(path).read_bytes().split(b'\n',1);num,cla=map(int,c[0].split()[2:]);Path(path).write_bytes(f'p cnf {num} {cla+len(units)}\n'.encode()+c[1]+b''.join(f'{x if v else -x} 0\n'.encode() for x,v in units.items()))
 run=sp.run([str(here.parent/'ico_mining'/'external'/'Cadical'/'build'/'cadical'),'-q',path],capture_output=True);assert run.returncode==10 and b'SATISFIABLE' in run.stdout;print('PASS',name,'w12 exact NMF/960, induced cycles',len(small),'fixed',len(fix),'fixed-support CNF SAT (including half/local ordering)',flush=True)
if __name__=='__main__':
 for name in sys.argv[1:] or ['rot_5','rot_3','central','rot_2','mirror']:control(name)
