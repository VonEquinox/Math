"""Integer-only validation of every grouped weighted ray, graph orbit cover, and residual native-box closure.
Uses numpy for bounded signed integer products; no optimization routine is called.
Usage: python check_near_dual.py 2 p19dual p19-box.log
"""
import numpy as np,itertools as it,collections,json,struct,sys,re,math
from pathlib import Path
P=Path(__file__).resolve().parent;m=int(sys.argv[1]);p=Path(sys.argv[2])
V=[j for j in range(1,128)if j.bit_count()<=3];n=len(V);E=[j for j in V if j.bit_count()==2];lev=np.array([j.bit_count()-1 for j in V]);L=np.array([7,21,35]);w=np.array([(10,2,1)[l]for l in lev]);Ix={v:i for i,v in enumerate(V)};co=set()
for r in (P.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*a,mask=map(int,r.split());co.add((d,tuple(sorted(a+[2*d-sum(a)]))))
cs=[]
for d,a in sorted(co):
 def hits(c):return np.array([sum(c[j]for j in range(7)if s>>j&1)==d for s in V],dtype='i8')
 f=hits(a);W=int(f@w);z=np.bincount(lev,weights=f,minlength=3).astype(int)
 if W>=37:cs.append((W,d,a,z,np.array([hits(x)for x in sorted(set(it.permutations(a)))],dtype='i8')))
cs.sort(key=lambda x:(-x[0],x[2]));u=[k for k,g in enumerate(cs)if g[0]==60];s=[k for k,g in enumerate(cs)if g[0]<60];profiles=[]
for j in [-1]+s:
 N=6+m-(j>=0)
 for c in it.combinations(range(N+6),6):
  q=[y-x-1 for x,y in zip((-1,)+c,c+(N+6,))];active=[(t,k)for t,k in zip(u,q)if k]
  if j>=0:active.append((j,1))
  net=(21-m)*np.array([2,10,20])-11*L+sum(k*cs[t][3]for t,k in active)
  if sum(max(0,-x)for x in net)<=2:profiles.append((active,net,0 if j<0 else 60-cs[j][0]))
G=[{s:sum(1<<g[j]for j in range(7)if s>>j&1)for s in V}for g in it.permutations(range(7))];left=set(it.combinations(E,m));graphs=[]
while left:
 f=min(left);orb={tuple(sorted(g[x]for x in f))for g in G};assert orb<=left;left-=orb;gg=[g for g in G if tuple(sorted(g[x]for x in f))==f];assert len(orb)*len(gg)==5040
 pts=set(it.combinations_with_replacement(V,2));mm=[]
 while pts:
  u0,v0=min(pts);sorb={tuple(sorted((g[u0],g[v0])))for g in gg};assert sorb<=pts;pts-=sorb;mm.append((Ix[u0],Ix[v0]))
 graphs.append((f,mm))
eligible={};bb=[]
for i,(f,marks)in enumerate(graphs):
 b=np.array([sum((e&v).bit_count()==1 for e in E if e not in f)for v in V]);bb.append(b)
 for k,(aa,net,lw)in enumerate(profiles):
  for a,b0 in marks:
   cnt=np.bincount(lev[[a,b0]],minlength=3);x=net+cnt
   if min(x)<0 or lw>3+w[a]+w[b0]:continue
   neg=np.isin(lev,np.flatnonzero(x==0));neg[[a,b0]]=1;eligible[i,k,a,b0]=neg
done=set();nr=0
for line in Path(str(p)+'-rays.jsonl').read_text().splitlines():
 i,k,fr,sl,y,marks=json.loads(line);assert tuple(fr)==graphs[i][0] and [tuple(x)for x in sl]==profiles[k][0];y=np.array(y,dtype='i8');assert len(y)==63 and max(abs(y))<=10**8+2
 M=sum(q*int(np.max(cs[t][4]@y))for t,q in profiles[k][0]);credit=int((11-bb[i])@y)-M
 for a,b in marks:
  key=(i,k,a,b);assert key in eligible and key not in done and not np.any((y<0)&~eligible[key]);assert credit-int(y[a]+y[b])>0;done.add(key)
 nr+=1
un=Path(str(p)+'-live.tsv').read_text().splitlines();rest=[(i,k,Ix[a],Ix[b])for i,k,a,b in (map(int,line.split()) for line in un)];assert len(rest)==len(set(rest))and set(rest)==set(eligible)-done
print('VERIFIED cutoff',21-m,'unlabelled cut graphs',len(graphs),'shape profiles',len(profiles),'eligible graph/profile/defect keys',len(eligible),'integer rays',nr,'strictly separated keys',len(done),'native-box remaining',len(rest),flush=True)
if len(sys.argv)>3:
 st=Path(sys.argv[3]).read_text().splitlines();checked=set();ns=0
 for line in st:
  mt=re.fullmatch(r'(\d+) graph (\d+) profile (\d+) fail (\d+) (\d+) nodes (\d+) status EXHAUSTED',line)
  if not mt:continue
  j,i,k,a,b,n=map(int,mt.groups());assert j not in checked and rest[j]==(i,k,Ix[a],Ix[b]);checked.add(j);ns+=n
 assert len(checked)==len(rest)and any(f'exact exclusions {len(rest)} cap-open 0 visited {ns}'in line for line in st)
 print('PASS every key excluded, including all',len(rest),'native residuals (',ns,'complete branch nodes).')
