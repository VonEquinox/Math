"""Genuine edge deletions, signed marked pairs and actual row types. Full combinatorial exhibit; no LP used."""
from itertools import combinations,permutations
from pathlib import Path
import sys
p=int(sys.argv[1]);m=21-p;out=Path(sys.argv[2]);mode=sys.argv[3]if len(sys.argv)>3 else 'full';src=Path(f'p{p}-necessary.in');rows=[list(map(int,l.split()))for l in src.read_text().splitlines()];domain={(v[2],tuple(v[-7:])):v for v in rows};assert len(domain)==len(rows) and all(x[4]==0 for x in rows)
if mode=='ledger':
 import json
 pick=json.loads(Path(f'p{p}-shadow-select.json').read_text());domain={k:v for k,v in domain.items()if pick[str(v[0])]==['not-yet']}
elif mode!='full':
 logs=sys.argv[4:];done={int(v[1])for f in logs for l in Path(f).read_text().splitlines()if(v:=l.split())[0]=='QUERY' and v[-2:]==['SAT','0']};domain={k:v for k,v in domain.items()if v[0]not in done}
V=[i for i in range(1,128)if i.bit_count()<=3];V1=[s for s in V if s.bit_count()==1];V2=[s for s in V if s.bit_count()==2];V3=[s for s in V if s.bit_count()==3];group=[]
for perm in permutations(range(7)):
 a=[0]*128
 for i in range(1,128):a[i]=a[i&(i-1)]|1<<perm[(i&-i).bit_length()-1]
 group.append(a)
uts=set(combinations(V2,m));G=[]
while uts:
 f=min(uts);st=[]
 for g in group:
  ff=tuple(sorted(g[e] for e in f));uts.discard(ff)
  if ff==f:st.append(g)
 G.append((f,st))
marked={(u,v) if u<=v else(v,u) for u in V1 for v in V};allrows=[]
for gi,(f,st)in enumerate(G):
 cur=marked.copy();demand={}
 while cur:
  a,b=min(cur);orb={tuple(sorted((g[a],g[b])))for g in st};cur-=orb;u,v=(a,b)if a.bit_count()==1 else(b,a);k=(1 if u==v else 2)if v.bit_count()==1 else (3 if u&v else 6)if v.bit_count()==2 else (7 if u&v else 14);demand.setdefault(k,[]).append((u,v))
 R=[]
 for (k,freq),v in domain.items():
  h=v[0];pairs=' '.join(f'{i} {d}'for i,d in enumerate(freq[:6])if d);n=sum(bool(x)for x in freq[:6]);
  for u,w in demand[k]:R.append(f'{gi} {h} {m} '+' '.join(map(str,f))+f' {u} {w} {n} {pairs}\n')
 allrows+=R
print('native pure signed worksheet cut',p,'graphs',len(G),'signed types',len(domain),'included marked graph/type systems',len(allrows),flush=True)
header=Path('p17pure-live.in').read_text().splitlines()[:7];out.write_text('\n'.join(header)+'\n'+str(len(allrows))+'\n'+''.join(allrows))
