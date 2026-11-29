"""Exact 420-denominator Lubell arithmetic for every normalized/actual 7D original physical row."""
from functools import lru_cache
from collections import defaultdict
from seven19_seed_price_replay import cube
layer=tuple(sum(1<<s for s in range(1,128)if min(s.bit_count(),8-s.bit_count())==i)for i in range(1,5))
@lru_cache(None)
def mass(h):
 return sum(u*(h&a).bit_count()for u,a in zip((60,10,4,3),layer))
@lru_cache(None)
def rowmass(row):
 d,*a=row;s=[0]*128;h=0
 for j in range(1,128):
  s[j]=s[j&(j-1)]+a[(j&-j).bit_length()-1]
  if s[j]==d:h|=1<<j
 return mass(h)
def minimum(S):
 b=357-sum(420-mass(h)for h in S);return 420-b
def filter_rows(T,cutoff):
 return [r for r in T if rowmass(tuple(r))>=cutoff]if cutoff else T

def active(original_rows,L):
 """Weighted mask of currently UNSATISFIED original points and exact floor.

 Each future row must carry at least weighted demand less the capacity of
 all other slots, counted only on this active mask. Counting a hit at a
 point which already has seven known hits cannot pay this floor.
 """
 raw=[max(0,7-sum(h>>s&1 for h in original_rows))for s in range(1,128)]
 u=sum(1<<s for s,r in enumerate(raw,1)if r)
 C=[d&u for d in layer]
 need=sum(w*raw[s-1]for d,w in zip(C,(60,10,4,3))for s in range(1,128)if d>>s&1)
 return need-420*(L-1),tuple(C)

def active_mass(h,C):
 return sum(u*(h&a).bit_count()for u,a in zip((60,10,4,3),C))
