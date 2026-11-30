"""One-big W20 sharp physical role/capacity test. Regenerates only own output."""
from pathlib import Path
import sys,subprocess,json,tempfile
P=Path(__file__).resolve().parent
R=P.parent
sys.dont_write_bytecode=True
sys.path.insert(0,str(R))
# Load the checked physical literal W20 graph, true H3 orbit and b positions.
s=(R/'t10_four_singleton_w20_saturated.py').read_text().split('\nP=set()\n',1)[0]
exec(s,globals())
P=Path(__file__).resolve().parent
CP=set()
for J in combinations(range(30),3):
 z=ker([V[j]for j in J])[0]
 U=[j for j,x in enumerate(V)if dot(z,x)==O]
 CP.update(mask(J)for J in combinations(U,5))
assert len(CP)==1716
# At width 20 or 21 there is just one possible selected true shared set.
Vset=set(Vs)
JQ=[]
for m in range(1<<len(Vs)):
 J={v for i,v in enumerate(Vs)if m>>i&1}
 cost=len(J)+30-sum(a in J and b in J for a,b in E)
 if cost<=21:JQ.append((m,cost))
assert JQ==[((1<<14)-1,20)],JQ
print('shared endpoint selections at total budget 20/21',JQ,flush=True)

CC=[(n,a,c,d,h)for n,a,c,d,h in json.loads((P/'generic_one_big_chart_masks.json').read_text())if n==20]
I=[len(CC)]
for n,a,c,d,h in CC:I.extend([*a,*c,*d,*h])
I.extend([*(u for e in K for u in e),len(b0),*b0,*Hh,*Gin,*D0,*[mask(i for i,x in enumerate(S[j])if x!=O)for j in range(30)],
          *[mask(i for i,x in enumerate(a)if x>0)for a in A],
          *[mask(i for i,x in enumerate(a)if x<0)for a in A],
          len(CP),*sorted(CP)])
with tempfile.TemporaryDirectory(prefix='ico_1big_N20_')as d:
 exe=Path(d)/'go'
 subprocess.run(['g++','-O3','-std=c++17',P/'generic_one_big_N20_physical.cpp','-o',exe],check=True)
 with(P/'generic_one_big_N20_physical_remaining.dat').open('w')as f:
  subprocess.run([exe],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)
