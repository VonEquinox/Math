"""Positive-only search. Trial objectives/candidate caps are not proof of nonexistence. Perturb genuine inverse-image potentials by actual edge columns or differences of true balanced partition arrays. Unclamped native B-only physical recovery."""
from itertools import combinations
from pathlib import Path
from collections import defaultdict
import json,random,sys,subprocess,tempfile
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));Edges=list(combinations(range(7),2));rng=random.Random(811913)
terms=[]
for f in ('h5','h3','h0'):
 F=p.parent.parent/'height_spectrum'/(f+'.txt')
 if not F.exists():continue
 R=[tuple(map(int,l.split()))[-7:]for l in F.read_text().splitlines()[1:]if len(l.split())==8 and all(s.lstrip('-').isdigit()for s in l.split())];assert len(R)==32 and all(sum(r)==2 for r in R)
 J=[0]*35
 for r in R:
  v=sorted((1-c for c in r if c!=1),reverse=True)
  if v not in([3,1,1],[2,2,1],[2,1,1,1]):continue
  t=tuple(i for i,c in enumerate(r)if(c==0 if v==[2,1,1,1]else c<=0));J[T.index(t)]+={ (3,1,1):1,(2,2,1):-2,(2,1,1,1):3}[tuple(v)]
 terms.append(tuple(sum(sum(r[i]for i in t)==1 for r in R)-13+J[j]for j,t in enumerate(T)))
q=json.loads((p/'surplus-h6-h7-ordered.json').read_text());gl=defaultdict(list)
for _,name,r,idx,P,x in q:
 _,k,h,a,b,c,d,e,y,z=r
 if int(name.split('_')[-1]) or max(e,d)>7 or y>4 or a+c>2:continue
 L=x+d-2*e+3*y;gl[L].append((r,P,x))
edge=[tuple(int(i in t and j in t)for t in T)for i,j in Edges];mon=[tuple(int(set(t)<=set(A)or set(t).isdisjoint(A))for t in T)for A in T];cache=set();jobs=[]
for i in range(25000):
 V=list(terms[i%len(terms)]);L=rng.choice(list(gl));n=(L-sum(V))//5
 if abs(n)>8:continue
 perturb=rng.randrange(4)
 moves=[rng.choice(edge)for _ in range(abs(n))];pair=[(rng.choice(mon if rng.randrange(2)else edge),rng.choice(mon if rng.randrange(2)else edge))for _ in range(perturb)]
 # Both mono arrays and edge arrays have mass 5 on seven labels; differing residue classes can shift gamma, so check a five-slice below.
 V=tuple(v+(1 if n>=0 else -1)*sum(m[j]for m in moves)+sum(a[j]-b[j]for a,b in pair)for j,v in enumerate(V));assert sum(V)==L
 if (130+sum(v for t,v in zip(T,V)if t[-1]<5))%3:continue
 forced=sum((max(0,-v)+1)//2 for v in V);possible=[(r,P,t)for r,P,t in gl[L]if r[7]>=forced]
 if not possible:continue
 for r,P,tt in rng.sample(possible,min(3,len(possible))):
  key=(tuple(r),V)
  if key in cache:continue
  cache.add(key);cost=rng.random()+.48*(r[7]-forced)+.07*(r[3]+r[5])+(.13 if r[2]==7 else 0)+.03*perturb
  jobs.append((cost,r,V))
jobs.sort();print('near-genuine signed-potential/complete-EY positive probes',len(jobs),'sources',len(terms),flush=True)
with tempfile.TemporaryDirectory()as wd:
 d=Path(wd);f=d/'job';g=d/'pool'
 for n,(_,r,V)in enumerate(jobs):
  f.write_text(' '.join(map(str,r))+'\n');g.write_text('potential '+' '.join(map(str,V))+'\nSUMMARY 13 '+str(sum(V))+' '+str(r[7])+' certified representations through 7 integralB 1\n')
  try:o=subprocess.check_output([sys.argv[1],f,g,'-1','1'],text=True,timeout=6)
  except subprocess.TimeoutExpired:continue
  assert 'verdict NO' in o or 'verdict YES' in o
  if 'verdict YES'in o:(p/'construct-signed-genuine.rows').write_text(o);print(o,flush=True);break
  if n%200==0:print('local only, probe',n,r[0],flush=True)
