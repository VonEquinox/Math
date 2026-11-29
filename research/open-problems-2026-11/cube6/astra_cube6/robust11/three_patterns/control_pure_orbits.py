from pathlib import Path
from itertools import combinations,combinations_with_replacement,permutations
import subprocess,collections
p=Path(__file__).resolve().parent;raw=(p/'pair-pure-mitm.in').read_text().splitlines();at=1;G=[];S={}
for i in range(10):
 k=int(raw[at]);at+=1;g=[]
 for l in raw[at:at+k]:
  z=list(map(int,l.split()));g.append(z[0]);S[z[0]]=z[1:]
 G.append(g);at+=k
def add(u,v):return(u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
def sig(E):
 t=(0,0,0,0,0)
 for s in E:t=add(t,S[s])
 return t
def opts(q,E,tx):
 f=p/f'pure-control-{q}.in';w=p/f'pure-control-{q}.out';f.write_text('\n'.join([' '.join(map(str,tx)),*raw[1:at],'1',' '.join(map(str,E))])+'\n');subprocess.run([p/'pair_pure_mitm',f,w,'0','1'],check=True,stdout=subprocess.DEVNULL);return {tuple(sorted(map(int,l.split()[2:])))for l in w.read_text().splitlines()}
# Symmetric artificial planted fields; independent labelled product, compare modulo S2xS5, not just 1 threshold.
def orbit(e):
 out=set()
 for a in ((0,1),(1,0)):
  for b in permutations(range(2,7)):
   s=a+b
   def move(v):
    y=sum(1<<s[j]for j in range(6)if v>>j&1);return y^127 if y&64 else y
   out.add(tuple(sorted(map(move,e))))
 return out
for q,E,seed in [(1,(0,0,0,0,2,0,0),G[4]+G[5]),(2,(5,0,0,5,0,0,0),G[0]+G[3])]:
 y=sig(seed);got=opts(q,E,y);full=set()
 for e in got:full.update(orbit(e))
 if q==1:br={tuple(sorted(z))for z in combinations_with_replacement(G[4]+G[5],2)if sig(z)==y}
 else:
  br=set();L=[(z,sig(z))for z in combinations_with_replacement(G[0],5)];R=[(z,sig(z))for z in combinations_with_replacement(G[3],5)]
  for e,a in L:
   for z,b in R:
    if add(a,b)==y:br.add(tuple(sorted(e+z)))
 assert br==full and tuple(sorted(seed))in full,(q,len(br),len(full))
 print('PASS pure symmetric full labelled comparison',q,'true survivors',len(br),'reduced survivors',len(got),flush=True)
# Native 32-column has weight 15 over two preserved holes. Ground truth exact zero lattice signature.
r=(-1,1,-2,1,1,1,1);s=[v for v in range(1,64)if sum(r[i]for i in range(6)if v>>i&1)==1];assert len(s)==15 and sig(s)==(0,0,0,0,0);rs=orbit(s);e=(4,0,0,4,1,0,6);res=opts(3,e,(0,0,0,0,0));assert bool(res&rs)
print('PASS actual 15-vertex 32 sheet orbit with nontrivial 6-edge allocation, 240 projective symmetries, genuine original-row point pattern recovered.')
