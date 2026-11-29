"""Apply rigorous unrestricted quota lemmas to the 11-label formulation; fix representative min-private triple label (not a symmetry hypothesis)."""
from positive_orbits import *
from refined_cnf import encode
import math,shutil

def fool(S,e):
 P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O and (S[i][e[1]]==O or S[e[0]][j]==O)];edges=[sum(1<<h for h,(a,b) in enumerate(P) if S[i][b]==O or S[a][j]==O) for i,j in P];best=[]
 def dfs(mask,seq):
  nonlocal best
  if len(seq)>len(best):best=seq[:]
  order=[];colors=[];q=mask;k=0
  while q:
   k+=1;a=q
   while a:
    z=a&-a;v=z.bit_length()-1;a^=z;q^=z;a&=~edges[v];order.append(v);colors.append(k)
  for t in reversed(range(len(order))):
   if colors[t]+len(seq)<=len(best):break
   v=order[t];dfs(mask&edges[v],seq+[v]);mask^=1<<v
 dfs((1<<len(P))-1,[]);return [e]+[P[i] for i in best]

def augment(base,out,triangle_num=26,full=True,extra_half=True):
 S=load(False);n,m,k=32,30,11;P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O];L=range(11);cnt=(n+m)*k;T={}
 for e in P:
  cnt+=k
  for l in L:cnt+=1;T[e,l]=cnt
 f=open(base,'rb');fst=f.readline().split();old,c0=map(int,fst[2:]);cnt=old;cla=[]
 def new():
  nonlocal cnt;cnt+=1;return cnt
 def add(*v):cla.append(v)
 priv={}
 for e in P:
  y=new();priv[e]=y;add(-y,*(T[e,l] for l in L));
 def count_lb(v,q): # sequential comparator network: requirement only, little need for reverse implications
  # Use Batcher bitonic sorting of booleans in descending order with true/false padding. Comparator direction forced if its outputs demanded true.
  v=list(v);nn=1<<(len(v)-1).bit_length();zero=new();add(-zero);v.extend([zero]*(nn-len(v)))
  n=len(v);k=2
  while k<=n:
   j=k//2
   while j:
    for i in range(n):
     u=i^j
     if u<=i:continue
     a,b=v[i],v[u];hi=new();lo=new();add(-hi,a,b);add(-lo,a);add(-lo,b)
     if (i&k)==0:v[i],v[u]=hi,lo
     else:v[i],v[u]=lo,hi
    j//=2
   k*=2
  # Since comparator outputs can only be weakened relative to OR/AND and the network monotone, forcing qth output is sound.
  add(v[q-1])
 anchor=orbs[0][2][0];add(T[anchor,0]);count_lb((T[e,0] for e in orbs[0][2]),3);count_lb([priv[e] for e in orbs[0][2]],triangle_num)
 if full:
  for o,q in [([0,1],71),([0,1,2],84),(list(range(10)),176)]:count_lb([priv[e] for j in o for e in orbs[j][2]],q)
 if extra_half:
  from reflection_search import Gtab,action
  B,C=393967375,72931325;A=[];R={};kernel=here/'half_delete'
  for path in kernel.glob('*.json'):
   meta=json.loads(path.read_text());
   if not meta.get('verified'):continue
   typ=meta['type'];a=meta['deleted'];b,c=B,C
   if typ=='r':b^=1<<a
   else:c^=1<<a
   for r,v in Gtab:R[action(r,b),action(v,c)]=True
  for b,c in sorted(R):
   qs=[]
   for l in L:
    y=new();qs.append(y);add(-y,*(1+i*k+l for i in range(n) if b>>i&1));add(-y,*(1+n*k+j*k+l for j in range(m) if c>>j&1))
   for a,b in combinations(qs,2):add(a,b)
  print('number of verified extra half deletions',len(R),flush=True)
 with open(out,'wb') as g:
  g.write(f'p cnf {cnt} {c0+len(cla)}\n'.encode());shutil.copyfileobj(f,g)
  for v in cla:g.write((' '.join(map(str,v))+' 0\n').encode())
 print('vars clauses',cnt,c0+len(cla),'private anchor',anchor,flush=True)
if __name__=='__main__':
 p=ArgumentParser();p.add_argument('base');p.add_argument('out');p.add_argument('--build',action='store_true');t=p.parse_args()
 if t.build:
  S=load(False);encode(S,11,t.base,fool(S,orbs[0][2][0]),True,True,True,True)
 augment(t.base,t.out)
