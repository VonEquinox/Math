"""Verify the Walsh signatures and modular reductions in the 22-cover proof, from the 63 true rows."""
from itertools import combinations
from collections import Counter
def comp(n,k):
    if k==1:yield (n,);return
    for i in range(n+1):
        for q in comp(n-i,k-1):yield (i,)+q
def groups():
    I=range(7);P=[s for n in [1,2,3] for s in combinations(I,n)];T=[s for n in [2,4,6] for s in combinations(I,n)]
    types=Counter()
    for b in comp(5,7):
        ty=tuple(sorted((x for x in b if x),reverse=True));types[ty]+=1
        hs=[set(s) for s in P if sum(b[i] for i in s)==len(s)-1];assert sum((10,2,1)[len(s)-1] for s in hs)==60
        for t in T:
            w=sum((-1)**len(s.intersection(t)) for s in hs)
            if len(t)==6:
                i=next(x for x in I if x not in t)
                expected=({5:-6}.get(b[i],-4) if ty==(5,) else {-1:0,1:-10}.get(b[i],0) if ty==(4,1) else {3:-15,2:5}.get(b[i],-5) if ty==(3,2) else -20*int(b[i]==1) if ty==(2,2,1) else 0)
                assert w==expected
            if len(t)==2 and ty in ((4,1),(2,2,1)):
                v=b.index(1);u=b.index(4) if ty==(4,1) else None;h=1 if ty==(4,1) else 2
                r=w-2*h*int(v not in t)
                assert r%4==0 and (r//4)%2==int(u is not None and u in t and v not in t)
            if ty not in ((3,1,1),(2,1,1,1),(1,1,1,1,1)):continue
            assert w%8==0
            if len(t)==4:
                R=set(I)-set(t);e={i for i in I if b[i]==1}
                if ty==(3,1,1):v=b.index(3);answer=int(e<=R)*(1+int(v in R))
                elif ty==(2,1,1,1):answer=3*int(e==R)
                else:answer=0
                assert -(w//8)==answer
            elif len(t)==2:
                if ty==(3,1,1):v=b.index(3);answer=-int(v in t and sum(b[i]==0 for i in t)==1)
                elif ty==(2,1,1,1):v=b.index(2);q={i for i in I if b[i]!=1};answer=(1-2*int(v in t))*int(set(t)<=q)
                else:answer=4*int(all(b[i]==0 for i in t))
                assert -(w//8)==answer
    print('All 462 Walsh columns checked:',dict(types))
if __name__=='__main__':groups()
