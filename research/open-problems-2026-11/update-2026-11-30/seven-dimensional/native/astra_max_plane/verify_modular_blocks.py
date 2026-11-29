"""Direct rational Boolean-subset test of the modular bound, all equality conditions and sparse construction."""
from fractions import Fraction as Q
from itertools import combinations,combinations_with_replacement
from math import comb
def test():
  ncase=neq=nzero=0
  for d in range(2,6):
    # Choose all integer numerators in a fixed finite interval, repeated values included.
    for n in range(2,8):
      den=[1]+[s*comb(n,s) for s in range(1,n+1)]
      for a in combinations_with_replacement(range(1-d,d+2),n):
        if any(x%d==0 for x in a):continue
        residues=[{sum(x)%d for x in combinations(a,k)} for k in range(1,n+1)]
        g=next((i+1 for i,r in enumerate(residues) if 0 in r),n+1)
        # Any fractional sum must be integral for a hit. Check q at the most restrictive valid choice.
        w=sum((Q(sum(sum(x)==d for x in combinations(a,k)),den[k]) for k in range(1,n+1)),Q(0))
        assert w<=Q(1,g)
        if g>n:assert w==0;nzero+=1
        elif n==g:assert (w==Q(1,g))==(sum(a)==d)
        else:
          eq=(len(set(x%d for x in a))==1 and max(map(sum,combinations(a,g)))<=d and sum(a[:(n//g)*g])>=d)
          assert (w==Q(1,g))==eq,(a,d,w,g)
        ncase+=1;neq+=w==Q(1,g)
  for r in range(3,11):
    for n in range(r+1,r+4):
      p=n-r;a=[Q(1)]*(p-1)+[Q(1,r-1)]*r+[1-p-Q(1,r-1)]
      w=sum((Q(sum(sum(x)==1 for x in combinations(a,k)),k*comb(n,k)) for k in range(1,n+1)),Q(0))
      assert w==Q(p,n)+Q(r,(r-1)*comb(n,r-1))
  print('Direct finite rational normals:',ncase,'equality cases:',neq,'no zero-residue subset:',nzero,'; 24 sparse counterexamples verified.')
if __name__=='__main__':test()
