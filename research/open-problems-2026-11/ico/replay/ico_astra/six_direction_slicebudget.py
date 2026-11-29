"""All signed six-direction rank-3 catalogue representatives: both shores now obey five-dimensional intermediate-cut budget. Apply rigorous support-size and residual-plane necessities (no genericity)."""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
from gale_five6_catalog import det
H=Path(__file__).parent
def loadbase():
 L=Path('/tmp/ico_sixclasses.dat').read_text().splitlines();i=0;pts={}
 while i<len(L):
  s=L[i].split();id,mg,key,z,g=map(int,s[:5]);a=list(map(int,s[6:]));pts[id]=[tuple(a[j:j+3])for j in range(0,18,3)];i+=1+g
 return pts
def census():
 P=loadbase();P0=Path('/tmp/ico_6raw30.list');Prov=Path('/tmp/ico_6prov30.list').read_text().splitlines();sup={n:defaultdict(list)for n in [30,32]};stats={n:Counter()for n in sup};Qout=[]
 prep={}
 for ci,D in P.items():
  T=[]
  for i,j in combinations(range(6),2):
   s=[(v>0)-(v<0)for x in D if (v:=det(D[i],D[j],x))or True];zz=sum(1<<k for k,u in enumerate(s)if not u)
   if any(a[0]==zz for a in T):continue
   T.append((zz,s))
  prep[ci]=T
 for l,pr in zip(P0.read_text().splitlines(),Prov):
  s=l.split();ci,z=int(s[0]),int(s[1]);m=[ord(v)-97 for v in s[2]];N=int(s[3]);C=list(map(int,s[4:]));p=pr.split();assert p[:4]==s[:4];id=int(p[4]);assert len(C)==N
  S=[c for c in C if c.bit_count()<4];slots=[(-1,0)]*z
  for h,n in enumerate(m):slots.extend([(h//2,1-2*(h%2))]*n)
  assert len(slots)==11;T=[]
  for mask,ss in prep[ci]:
   d0=[0 if j<0 else t*ss[j]for j,t in slots];Pplus=sum(s>0 for s in d0);Pneg=sum(s<0 for s in d0);L0=sum(1<<i for i,s in enumerate(d0)if s==0);T.append((L0,Pplus,Pneg,L0.bit_count()+Pplus*Pneg))
  v=min(x[3]for x in T)
  for n in (30,32):
   if N<n:continue
   k=9 if n==30 else 3;stat=stats[n];stat['raw']+=1
   if v<12:continue
   stat['slice']+=1
   if len(S)<k:continue
   stat['short']+=1
   # On the P shore rank(AU)>=2, hence failed positive circuits cannot all be uniquely supported on one quotient plane.
   # NOTE a support of size<=2 may lie on several different planes, so no line-rank assumption is made on it here.
   prof=(len(S),min(v,19));sup[n][id].append((ci,z,s[2],N,v,len(S)));stat['admissible']+=1
 for n,groups in sup.items():
  out=[];rawtot=sum(map(len,groups.values()));DIST=Counter(len({r[4:]for r in L})for L in groups.values());assert all(len({r[5]for r in L})==1 for L in groups.values()) # equal combinatorial circuits; signed slice budgets may distinguish some equivalent reduced support dictionaries
  for id,L in sorted(groups.items()):
   ci,z,m,N,v,S=L[0];out.append(f'{id} {N} {v} {S} {ci} {z} {m} {len(L)}')
  (H/f'six_direction_slice_{n}.dat').write_text('\n'.join(out)+'\n');print('six-direction shore',n,stats[n],'surviving canonical circuit/rank structures',len(groups),'raw orientation rep count',rawtot,'short distributions',dict(sorted(Counter(v[0][5]for v in groups.values()).items())),flush=True)
if __name__=='__main__':census()
