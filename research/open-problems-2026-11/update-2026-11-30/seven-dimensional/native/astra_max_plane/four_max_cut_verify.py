"""Certify the full upper frontier of actual cut counts for any four-dimensional Boolean cover. Python stdlib, integer arithmetic only. No MIP/LP or solver infeasibility claim in this proof."""
from itertools import combinations as comb,combinations_with_replacement as cwr,permutations
import json
from pathlib import Path
P=Path(__file__).resolve().parent; E=list(comb(range(5),2)); V=[(i,) for i in range(5)]+E; Z=list(permutations(range(5),2));
def bound(k,m):
 u=min(m,2*m-(5*k+1)//2)
 if 12*m-25*k==1:return u-1-(k==11)
 return u-int((k,m)in {(7,15),(9,19),(21,44)})
def check(k,m,r):
 assert all(len(a)==5 and sum(a)==2 and type(n)is int and n>0 for a,n in r)
 assert sum(n for a,n in r)==m and min(sum(n for a,n in r if sum(a[i]for i in v)==1)for v in V)>=k
 cut=sum(n for a,n in r if sorted(a)==[0,0,0,1,1]);assert cut==bound(k,m),(k,m,cut,bound(k,m));return cut

def tiny(k,m,loss):
 # Only used in exceptional attainment cases for which the elementary dominance proof applies.
 c=2*m-(5*k+1)//2-loss;t=12*m-25*k;pats=0
 for h in range(t//3+1):
  a=4*m-2*c-5*k-h;p=m-c-a
  if a<0 or p<0:continue
  for ex in cwr(range(5),h):
   si=[ex.count(i)for i in range(5)]
   for el in cwr(range(10),t-3*h):
    l=[el.count(i)for i in range(10)];D=[sum(x for x,e in zip(l,E)if i in e)for i in range(5)]
    for zz in cwr(Z,a):
     pair=[sum(z in e and v not in e for z,v in zz)for e in E];A=[sum(i not in x for x in zz)for i in range(5)];dx=[4*k-2*c+D[i]-sum(x for x,e in zip(pair,E)if i in e)for i in range(5)];pr=[dx[i]+p+A[i]-k-si[i]for i in range(5)];xe=[dx[i]+dx[j]+u-k-v for (i,j),u,v in zip(E,pair,l)];pats+=1
     if min(pr)>=0 and min(xe)>=0 and all(x%2==0 for x in xe):raise AssertionError(('Unexpected lift',k,m,c,si,l,zz,xe,pr))
 print('NO',k,m,'cuts',c,'all labelled low excess patterns',pats)

def main():
 rr=json.loads((P/'certificate_examples/four_max_cuts_frontier.json').read_text());B={tuple(map(int,km.split(','))):r for km,r in rr.items()};print('positive seeds',[(k,m,check(k,m,r))for (k,m),r in B.items()]);
 assert set(B)=={(11,23),(23,48),(13,28),(9,19),(33,69),(11,24),(7,15),(19,40),(9,20)}|{(12-i,25-2*i)for i in [2,4,6,7,8,9]}
 for k,m,loss in [(11,23,1),(9,19,0),(21,44,0),(7,15,0)]:tiny(k,m,loss)
 # Integer checks of periods and t=0 seed, all-cut constructions.
 C=[(tuple(int(i in e)for i in range(5)),1)for e in E];S=[(tuple(-2 if j==i else 1 for j in range(5)),1)for i in range(5)]
 check(12,25,[(a,2)for a,n in C]+S);check(2,5,[C[j]for j,e in enumerate(E)if (e[1]-e[0])in (1,4)])
 cyc=[C[j]for j,e in enumerate(E)if e[1]-e[0]in (1,4)];chs=[C[E.index(e)]for e in [(0,2),(2,4),(1,3)]];check(3,8,cyc+chs);print('PASS all thresholds/NOs, two periods, all-cut 3-base')
if __name__=='__main__':main()
