"""Safe per-profile necessary support screen for total-rank-two polar outers with exactly four genuinely failed physical targets. Every per-label support is a superset over all its true cone rays. Optional cells never forced. Missing a proven rank-ten minor twice, a physically uncovered positive, or incompatible genuine private cells is fatal."""
from polar_dd_audit import dd,S
from polar_capacity_census import reps
from deleted_ten_half import catalog
from polar_ranktwo_four_failure_markings import shape
from positive_orbits import G
from refined_cnf import O,sign,sub,mul
from itertools import combinations
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json,sys
h=Path(__file__).parent
@lru_cache(None)
def rect(r,c):
 return sum(c<<(32*(b.bit_length()-1))for b in low(r))
def low(t):
 while t:
  b=t&-t;yield b;t^=b
def bit(m,g):return sum(1<<g[b.bit_length()-1]for b in low(m))
@lru_cache(None)
def rays(D):return dd(D,'/tmp/ico_polar_dd')[0]
def marked():
 import itertools
 M=json.loads((h/'polar_ranktwo_four_failure_marks.json').read_text());P=set()
 for n,s in M:
  st=set(tuple(sorted((bit(b,g),bit(t,g))for b,t in s))for g in itertools.permutations(range(4)));assert len(st)==n;P|=st
 assert len(P)==9887;return P
def run(K,P):
 R=[g for g in G if {g[j]for j in K}==set(K)];I=[tuple(K.index(g[a])for a in K)for g in R];I=list(set(I));pend=set(P);profiles=[]
 while pend:
  p=min(pend);orb={tuple(sorted((bit(b,g),bit(t,g))for b,t in p))for g in I};assert orb<=pend;pend-=orb;profiles.append((p,len(orb)))
 Er=sum(1<<(32*i+j)for i,row in enumerate(S)for j,v in enumerate(row)if v!=O);H=[rect(c,r)for r,c in sorted(catalog())];Hn=(1<<len(H))-1;A=sum(1<<i for i in K);masks={};miss={};family={};FP={};ap=[0]*16
 for t in range(16):ap[t]=sum(1<<j for i,j in enumerate(K)if t>>i&1)
 for b,t in sorted({x for p,n in profiles for x in p}):
  D=tuple(K[i]for i in range(4)if b>>i&1);g=rays(D);T=ap[t];rs=tuple((r,c&(~A|T))for r,c in g if not(T&~c)and c&(~A|T));family[b,t]=rs;u=0
  for r,c in rs:u|=rect(r,c)
  masks[b,t]=u;miss[b,t]=sum(1<<j for j,q in enumerate(H)if not(q&u))
 Iw=[o.bit_length()-1 for o in low(Er)]
 @lru_cache(None)
 def conflict(e):
  i,j=divmod(e,32);return sum(1<<f for f in Iw if f!=e and ((a:=f//32)!=i and (b:=f%32)!=j)and sign(sub(mul(S[i][j],S[a][b]),mul(S[i][b],S[a][j])))>0)
 def test(p):
  un=mo=mj=0
  for c in p:
   y=miss[c]
   if mj&y:return 1
   mj|=y;z=masks[c];mo|=un&z;un|=z
  if un!=Er:return 2
  pri=Er^mo
  for c in set(p):
   z=pri&masks[c]
   while z:
    v=z&-z;z^=v
    if z&conflict(v.bit_length()-1):return 3
  return 0
 st=Counter();keep=[]
 for p,n in profiles:
  s=test(p);st[s]+=n
  if not s:keep.append([n,p])
 tag='_'.join(map(str,K));print('K',K,'physical stabilizer actions',len(I),'true labelled profiles',len(P),'distinct physical reps',len(profiles),'sieve status in [remain,miss two minors,missing cells,private pair]',dict(st),'remaining reps',len(keep),flush=True);(h/f'polar_r2_k4_sieve_{tag}.json').write_text(json.dumps({'K':K,'status':dict(st),'keep':keep},separators=(',',':'))+'\n')
if __name__=='__main__':
 P=marked();sh,mo=map(int,sys.argv[1:3]);R=reps(4)
 for j,(K,o)in enumerate(R):
  if j%mo==sh:run(K,P)
