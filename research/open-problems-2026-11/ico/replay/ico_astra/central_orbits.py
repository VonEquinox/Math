from equivariant_cnf import *
from positive_orbits import orbs
import numpy as np

def run(out):
 k=11;path='/tmp/ico_centerbase5.cnf';N,cache=make('central',5,path,True,k);g,_=groupelt('central');rr=np.load(here/'rectangle_orbit_counts.npz')['reps'];act=lambda a,p:sum(1<<x for i,x in enumerate(p) if a>>i&1);rsel=[(int(a),int(b),int(w)) for a,b,w in rr if int(a)==act(int(a),g[:32]) and int(b)==act(int(b),g[32:])];assert len(rsel)==44 and sum(w for a,b,w in rsel)==1298;num=len(N);cs=[]
 def new():
  nonlocal num;num+=1;return num
 cho=[]
 for a,b,w in rsel:
  u=new();cho.append(u)
  for i in range(32):cs.append((-u,(1 if a>>i&1 else -1)*cache['r',i,10]))
  for j in range(30):cs.append((-u,(1 if b>>j&1 else -1)*cache['c',j,10]))
 cs.append(cho);S=load(False);P=[(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O];aux={}
 def flag(e):
  z=tuple(sorted(cache['t',*e,l] for l in range(k)))
  if z not in aux:u=new();aux[z]=u;cs.append((-u,*z))
  return aux[z]
 def count(v,h):
  w0=new();cs.append((-w0,));n=1<<(len(v)-1).bit_length();v=v+[w0]*(n-len(v));u=2
  while u<=n:
   j=u//2
   while j:
    for i in range(n):
     o=i^j
     if o<=i:continue
     a,b=v[i],v[o];hi=new();lo=new();cs.extend([(-hi,a,b),(-lo,a),(-lo,b)]);v[i],v[o]=(hi,lo) if (i&u)==0 else (lo,hi)
    j//=2
   u*=2
  cs.append((v[h-1],))
 for I,h in [([0],26),([0,1],71),([0,1,2],84),(list(range(10)),176)]:count([flag(e) for u in I for e in orbs[u][2]],h)
 imp=Path(path).read_bytes();first,rest=imp.split(b'\n',1);oldc=int(first.split()[3]);
 with open(out,'wb') as f:
  f.write(f'p cnf {num} {oldc+len(cs)}\n'.encode());f.write(rest)
  for v in cs:f.write((' '.join(map(str,v))+' 0\n').encode())
 print('44 orbits/1298 stable rectangles, combined conditional CNF',num,oldc+len(cs),flush=True)
if __name__=='__main__':run(sys.argv[1]);
