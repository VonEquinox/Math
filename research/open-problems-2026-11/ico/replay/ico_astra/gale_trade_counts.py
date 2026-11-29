'''Balanced positive 2- and 3-trades in each four-line circuit dictionary.'''
from gale_rankthree_fourlines import enumerate0
from itertools import combinations
from collections import defaultdict

def counts(C):
 P=[sum(1<<(2*i)for i in range(11)if c>>i&1)for c in C];vs=[]
 for t in(2,3):
  H=defaultdict(list)
  for x in combinations(range(len(C)),t):H[sum(P[i]for i in x)].append(sum(1<<i for i in x))
  vs.append(sum(not (a&b)for A in H.values()for a,b in combinations(A,2)))
 return vs
if __name__=='__main__':
 for nm,C in sorted(enumerate0(30).values(),key=lambda x:len(x[1])):print(nm,len(C),counts(C),flush=True)
