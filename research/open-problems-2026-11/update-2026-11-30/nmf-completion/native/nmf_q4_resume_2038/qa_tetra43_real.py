"""Check actual true prior versus tetrahedron outputs: any filtered genuine canonical leaf must itself exhibit an independent concrete K4-edge labeling after row/column restriction."""
from collections import Counter
from itertools import combinations,permutations
from pathlib import Path
from functools import cache
import os,re,sys,time,subprocess as sp
from run_m43_census import S,g
from m43_survivor_modes import parameters
W=Path(__file__).resolve().parent;D=Path('/tmp/euler_nmf_work');Z=W/'rank8_m43_tetra_qa';Z.mkdir(exist_ok=True)
while not(D/'r8_43gen_tetra').exists():time.sleep(2)
time.sleep(1)
C={k:v for k,v in os.environ.items()if not k.startswith('ROW_PREFIX')and k not in('M43_TARGETS','ROW_CLASS_ORDER','SIG_ASC','COL_REVERSE','FLIP_DEGREE','ROW_ORDER','CAN_EARLY_MASK')}
ed=list(combinations(range(4),2))
@cache
def perms(n):return list(permutations(ed,n))
def genuine(cols,p,q):
 R=[sum(1<<j for j,x in enumerate(cols)if x>>i&1)for i in range(p)]
 for Ns,P,Q in [(R,p,q),(cols,q,p)]:
  n=P-4
  if n not in (5,6):continue
  for V in combinations(range(P),n):
   G={tuple(t for t,i in enumerate(V)if Ns[i]>>j&1)for j in range(Q)}
   if any(len(T)>=4 for T in G):continue
   G=[T for T in G if len(T)>=3]
   for perm in perms(n):
    if all(all(any(all(c not in perm[b]for b in T if b!=i)for c in perm[i])for i in T)for T in G):return True
 return False
for p,q,i,mode in [(9,9,251,137),(10,10,4292,140),(10,10,3072,147),(10,10,652,147),(9,9,433,137),(10,9,2455,137)]:
 ref=W/'rank8_m43_deepcan_qa'/f'{p}x{q}_{i}_{mode}_1016';B=Counter(Path(str(ref)+'.raw').read_bytes().splitlines());lg=Path(str(ref)+'.log').read_bytes();n0=int(re.search(rb'visits (\d+)',lg)[1])
 A=[(a,b)for a in S(p)for b in S(q)if(p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)]
 env=dict(C,**parameters(mode),CAN_EARLY_MASK='1016');r=sp.run([str(D/'r8_43gen_tetra'),*map(str,(p,q,7,43,i,len(A)))],env=env,capture_output=True,check=True);cur=Counter(r.stdout.splitlines());n=int(re.search(rb'visits (\d+)',r.stderr)[1]);hits=int(re.search(rb'SELECT-K4 (\d+)',r.stderr)[1]);assert not(cur-B)and n<=n0
 for oldleaf in B-cur:assert genuine(list(map(int,oldleaf.split())),p,q)
 name=f'{p}x{q}_{i}';(Z/(name+'.raw')).write_bytes(r.stdout);(Z/(name+'.log')).write_bytes(r.stderr);print('PASS',p,q,i,'previous',n0,'new',n,'tetra prunes',hits,'raw',sum(B.values()),sum(cur.values()),'all new exclusions from original certified',flush=True)
