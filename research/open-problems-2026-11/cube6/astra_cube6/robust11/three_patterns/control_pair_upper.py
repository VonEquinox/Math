from itertools import combinations
from pathlib import Path
import random,subprocess,json
p=Path(__file__).resolve().parent;v=[];T={15:[],20:[],16:[],24:[],32:[]}
for bars in combinations(range(11),6):
 c=[];prev=-1
 for h in(*bars,11):c.append(1-(h-prev-1));prev=h
 if not ((sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[2:])==0 and min(c[2:])>=-1)):continue
 h=[int(sum(c[j]for j in range(6)if s>>j&1)==1)for s in range(64)];T[sum(h)].append(len(v));v.append(h)
rng=random.Random(930);f=p/'pair-upper-control.in';o=p/'pair-upper-control-out.txt';N=30
with f.open('w')as z:
 for i in range(N):
  a=rng.randrange(3);b=rng.randrange(6);c=rng.randrange(6);d=rng.randrange(3,12);e=27-a-b-c-d;ids=sum([rng.choices(T[j],k=n)for j,n in ((15,a),(20,b),(16,c),(24,d),(32,e))],[]);assert len(ids)==27
  h=[sum(v[x][s]for x in ids)for s in range(64)];print(i,i,27,*h,file=z)
r=subprocess.run([p/'pair_double_upper',f,o],capture_output=True,text=True,check=True);g={int(l.split()[1]):int(l.split()[-1])for l in r.stdout.splitlines()};assert len(g)==N and min(g.values())>0
print('PASS all',N,'known true 27-row systems from native 156 columns survived the exact upper and full fourth-order filters; mixed 32/221/311/2111/cut with repeated rows.')
