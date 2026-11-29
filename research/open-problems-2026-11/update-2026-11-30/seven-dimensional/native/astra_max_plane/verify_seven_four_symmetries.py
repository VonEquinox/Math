"""Native integer replay of the four *actual* first LP-optimal uniform periods for the 7-cube."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
import json
D=Path(__file__).parent/'certificate_examples'
def load(name):
 J=json.loads((D/name).read_text());C=Counter()
 for r in J['planes']:
  v=tuple(r['normal']);v=v+(2-sum(v),);c=r.get('mult',r.get('multiplicity'));assert v not in C and type(c)is int and c>0;C[v]=c
 return C
def check(C,k,name,swaps=(),rotation=False):
 for a,u in C.items():
  assert len(a)==8 and sum(a)==2 and max(a)<=1 and type(u)is int and u>0
  for i in swaps:
   b=list(a);b[i],b[i+1]=b[i+1],b[i];assert C[tuple(b)]==u
  if rotation:assert C[a[1:]+a[:1]]==u
 Y=[sum(m for a,m in C.items()if sum(a[j]for j in range(7)if S>>j&1)==1)for S in range(128)]
 assert Y[0]==0 and Y[1:]==[k]*127 and sum(C.values())==Fraction(363,140)*k
 print(name, 'k',k,'multiplicity',sum(C.values()),'distinct',len(C),'native',dict(Counter(Y)))
def main():
 check(load('first_period_n7_k140.json'),140,'unrestricted')
 B=Counter()
 for s in range(1,128):
  t=s.bit_count();assert 420%(t*comb(7,t))==0;B[tuple(s>>j&1 for j in range(7))+(2-t,)]=420//(t*comb(7,t))
 check(B,420,'visible-S7',range(6))
 check(load('seven_round_j000_k0560.json'),560,'regular-C8',rotation=True)
 v=json.loads((D/'fib_sym_first_N008.json').read_text())['pair_and_star'];assert len(v)==6
 C=Counter()
 for U in combinations(range(8),2):C[tuple(int(i in U)for i in range(8))]=v[0]
 for j,z in enumerate(v[1:],2):
  for h in range(8):
   for U in combinations([i for i in range(8)if i!=h],j+1):C[tuple(1-j if i==h else int(i in U)for i in range(8))]=z
 check(C,1680,'whole-S8',range(7))
if __name__=='__main__':main()
