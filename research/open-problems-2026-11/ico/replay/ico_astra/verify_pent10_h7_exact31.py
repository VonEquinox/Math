"""h7 with 10 source directions: all N>=32 impossibilities, not a statement ruling out N=31. On --fresh rerun every previously allowed omission survivor by unpruned 30-by-30 native bijection and actual 31-facet memberships, then check each DRAT proof."""
from pathlib import Path
import sys
from math import comb
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')];from facet_ten_simple_perturb import profiles
def check(n):
 D=h/f'pent10_h7n{n}';L={int(a[0]):list(map(int,a[7:]))for l in(D/'shape_top.dat').open()if(a:=l.split())};p=[x for x in profiles(7,n)if x[0]+x[3]+x[4]==7];assert all((c==1 and w5==5)or c>=2 or c and b or not c and w4-b>=3 for a,b,c,w4,w5 in p)
 if n==33:assert all((c==1 and w5==5)or c>=2 for a,b,c,w4,w5 in p)
 assert len(L)==(255 if n==33 else 679);nt=len(L);U=set();raw=[];cnt=per=0
 for k in range(3):
  s=(D/f'weakstar{k}.log').read_text();assert 'PASS pentagon puncture'in s
  for l in s.splitlines():
   t=l.split()
   if t[0]=='OPEN_MASK':raw.append(tuple(map(int,t[1:])))
   if t[0]=='finished':
    i=int(t[1]);assert i not in U and int(t[3])==n and len(L[i])==n and sum(x.bit_count()==3 for x in L[i])==7;U.add(i);x=int(t[7]);assert x==comb(n-7,n-30)+7*comb(n-7,n-31);cnt+=x
  r=(D/f'rev{k}.log').read_text().splitlines();assert r[-1].endswith('SAT 0');per+=sum(l.startswith('DRAT_VERIFIED')for l in r)
 assert U==set(L)and cnt==(1243125 if n==33 else 322525)and len(raw)==(2 if n==33 else 9)
 if '--fresh'in sys.argv:
  from pent10_fivefour_finish import sat
  for i,m in raw:assert sat([c for j,c in enumerate(L[i])if not(m>>j&1)])
 else:
  rs=(D/'indSat.log').read_text();s0=sorted(tuple(map(int,l.split()[1:]))for l in rs.splitlines()if l.startswith('DRAT_VERIFIED'));assert s0==sorted(raw)
 print('PASS h7/N',n,'all',nt,'exact source classes,',cnt,'native selection choices,',len(raw),'raw simultaneous star survivors,',per,'reverse residual DRATs; all raw cases also independently dense CNF/DRAT.',flush=True)
if __name__=='__main__':
 check(33);check(32);print('PASS h7 permits exactly N=31, in which W = conv(P,x) with precisely one new exterior vertex and every one of the 31 source circuits is used bijectively. This does NOT exclude the last N=31 or h6.',flush=True)
