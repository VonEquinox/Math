"""Whole-matrix support SAT with latent true midpoint memberships and pooled Radon tuple constraints, never replacing them by maximalized memberships."""
from ordinary_candidates import *
from even_rank_one import road,vc,groupelt
from reflection_search import G
from itertools import combinations
def candidates():
 ret=set();ngeom=[]
 for fn in sorted(here.glob('*_radon.json')):
  for h in json.loads(fn.read_text()):
   u,v=h['witnesses'];
   if u.bit_count()>=5 and v.bit_count()>=5:
    # Five of independent axes remain independent; no coupling rank assumption between the two test choices.
    uu=sum(1<<i for i in [i for i in range(16)if u>>i&1][:5]);vv=sum(1<<i for i in [i for i in range(15)if v>>i&1][:5]);ret.add((uu,vv))
 return sorted(ret)
def run(out,nseeds=1,scope='union',cp='sparse',w=11):
 path='/tmp/ico_radon_ordinary.cnf';Z=ordinary(path,w);head,rest=Path(path).read_bytes().split(b'\n',1);nv,nc=map(int,head.split()[2:]);newf=[]
 def new():
  nonlocal nv;nv+=1;return nv
 def add(*v):newf.append(v)
 T=[];axis=[]
 for side,pairs in enumerate([road,vc]):
  a=[]
  for i,j in pairs:
   ids=[new()for l in range(w)];a.append(ids)
   for l,v in enumerate(ids):z=1+((32 if side else 0)+i)*w+l;h=1+((32 if side else 0)+j)*w+l;add(-v,z,h)
  T.append(a);axis.append({d:i for i,p in enumerate(pairs)for d in p})
 # Z only denotes a chosen witness of allowed rectangular membership. At every positive cell at least one label must
 # be a possible owner on both true midpoint shores. This does not require optional enlarged rows or columns to be genuinely positive.
 for x,(i,j)in enumerate(E):
  g=[]
  for l in range(w):
   v=new();g.append(v);add(-v,Z[x][l]);add(-v,T[0][axis[0][i]][l]);add(-v,T[1][axis[1][j]][l])
  add(*g)
 if cp=='sparse':
  idx={e:x for x,e in enumerate(E)};pp=[((0,1),(24,2)),((0,4),(1,6)),((0,4),(24,12))]
  orb={tuple(sorted((idx[g[i],g[32+j]],idx[g[a],g[32+b]])))for(i,j),(a,b)in pp for g in G}
  for x,y in orb:
   for l in range(w):add(*(z for k in range(w)if k!=l for z in (Z[x][k],Z[y][k])))
 from even_common_exception import perm_axes
 P=[road,vc];gp=[]
 for g in G:
  gp.append([[axis[s][g[32*s+i]]for i,j in pp]for s,pp in enumerate(P)])
 def perm(m,p):return sum(1<<v for i,v in enumerate(p)if m>>i&1)
 # Different 5-tuples must *individually* be affine dependent on a chosen rank≤4 shore. We assert, more strongly than a cover-by-cover cut,
 # there exists one global shore with every tuple dependent. This is universally necessary, since rank(A)+rank(C)≤9.
 branch=new();dep={};un={};eq={};
 def uni(s,m,l):
  key=s,m,l
  if key in un:return un[key]
  a=[T[s][i][l]for i in range(len(P[s])) if m>>i&1]
  if len(a)==1:un[key]=a[0];return a[0]
  v=new();un[key]=v;add(-v,*a)
  for x in a:add(-x,v)
  return v
 def equal(s,p,n):
  k=(s,min(p,n),max(p,n))
  if k not in eq:
   v=new();eq[k]=v
   for l in range(w):
    a,b=uni(s,p,l),uni(s,n,l);add(-v,-a,b);add(-v,a,-b)
  return eq[k]
 def D(s,m):
  k=s,m
  if k in dep:return dep[k]
  v=new();dep[k]=v
  if m.bit_count()==1:add(-v);return v
  subs=[D(s,m^(1<<i))for i in range(len(P[s]))if m>>i&1];b=m&-m;p=(m-1)&m
  while p:
   if p&b:subs.append(equal(s,p,m^p))
   p=(p-1)&m
  add(-v,*subs);return v
 masks=[set(),set()];seeds=candidates()
 if scope=='all':
  for s in (0,1):
   for h in combinations(range(len(P[s])),5):masks[s].add(sum(1<<i for i in h))
 else:
  for a,b in seeds[:nseeds]:
   for f,g in gp:masks[0].add(perm(a,f));masks[1].add(perm(b,g))
 if scope in ('A','C'):add(branch if scope=='A'else -branch)
 for s in range(2):
  for m in sorted(masks[s]):add(-branch if s==0 else branch,D(s,m))
 with open(out,'wb')as f:f.write(f'p cnf {nv} {nc+len(newf)}\n'.encode());f.write(rest);f.writelines((' '.join(map(str,v))+' 0\n').encode()for v in newf)
 print('original globally free labels with pooled latent-support linear-dependence disjunction; #distinct five-tuples',list(map(len,masks)),'variables clauses',nv,nc+len(newf),'initial candidate witnesses',len(seeds),scope,cp,flush=True)
 return T,axis,branch
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 1,sys.argv[3]if len(sys.argv)>3 else'union',sys.argv[4]if len(sys.argv)>4 else'sparse')
