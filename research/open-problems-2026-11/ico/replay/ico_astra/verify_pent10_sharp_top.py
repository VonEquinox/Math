"""Check complete certificates of pentagon-puncture top stratum: labelled geometry catalogue, independent allowable-sequence source catalogue, every star-omission denominator, both-shore completion and all raw residual DRAT verifications. --fresh replays the four independent unpruned native target-layout clauses and proofs again."""
from pathlib import Path
from collections import Counter
from math import comb
import sys
h=Path(__file__).resolve().parent;D=h/'pent10_fivefour';sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
from facet_ten_simple_perturb import profiles
def run():
 assert {a for a in profiles(7,34)if a[0]+a[3]+a[4]==7}=={(0,1,1,2,5)} and not profiles(7,35) and not profiles(6,37)
 assert {a for a in profiles(6,36)if a[0]+a[3]+a[4]==6}=={(0,1,1,1,5),(1,0,1,0,5)}
 A={int(t[0]):list(map(int,t[7:]))for l in(D/'shape_top.dat').open()if(t:=l.split())};Z={};L=[]
 for k in range(3):
  T=(D/f'weakstar{k}.log').read_text().splitlines();assert any(l.startswith('PASS')for l in T)
  for l in T:
   t=l.split()
   if not t:continue
   if t[0]=='OPEN_MASK':L.append(tuple(map(int,t[1:])))
   if t[0]!='finished':continue
   i,n,u,v=map(int,(t[1],t[3],t[7],t[-2]));C=A[i];tt=sum(c.bit_count()==3 for c in C);assert n==len(C)and i not in Z and u==sum(comb(tt,j)*comb(n-tt,n-30-j)for j in range(tt-5));Z[i]=(u,v)
  assert 'SAT 0' in (D/f'rev{k}.log').read_text()
 assert set(Z)==set(A)and sum(x for x,y in Z.values())==3206970 and len(L)==sum(y for x,y in Z.values())==4
 sat=[tuple(map(int,l.split()[1:]))for l in(D/'indrawsat.log').open()if l.startswith('DRAT_VERIFIED')];assert sorted(sat)==sorted(L);B=(D/'both_reduce.log').read_text();assert all(s in B for s in ('PASS exact relabeling H/N 7/34','classes 25','PASS exact relabeling H/N 6/36','classes 88'));s0=(D/'sweep_reduce.log').read_text();assert '7/34 literal distinct 470 classes 25' in s0 and '6/36 literal distinct 1750 classes 88'in s0
 for i in range(8):assert 'consistent allowable sequences 4383' in(D/f'sweep{i}.log').read_text()and not(D/f'sweep{i}.err').read_text()
 if '--fresh' in sys.argv:
  from pent10_fivefour_finish import sat
  for i,m in L:assert sat([c for j,c in enumerate(A[i])if not(m>>j&1)])
 print('PASS removed pentagonal row+ten true directions; h7 requires N<=33. 44 source strata (25 h7N34 +19 h6N35 in two-rich family), 3206970 true native choices, four raw joint-star survivors; both rooted propagation and fresh dense SAT/DRAT exclude four. Independent 4383 allowable sequences return exactly same 25 h7N34 classes plus 88 h6N36 source classes; the latter source count alone is not an exclusion.',flush=True)
if __name__=='__main__':run()
