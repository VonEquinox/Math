"""Twenty cuts plus 2- and 5-cycles. Check every native six-coordinate Boolean vector. Labels 1..6 are native bits, label 7 the projective anchor."""
from itertools import combinations,product
from collections import Counter
cuts=[set(v)for v in combinations(range(7),2)if v!=(0,1)];cc=[tuple(int(j in e)for j in range(7))for e in cuts]
for a,b in [(0,1),(1,0),(2,3),(3,4),(4,5),(5,6),(6,2)]:
 c=[1]*7;c[a]=0;c[b]=-3;cc.append(tuple(c))
assert len(cc)==len(set(cc))==27 and all(sum(c)==2 for c in cc);hist=Counter();nativeloss=[]
for x in product((0,1),repeat=6):
 n=sum(sum(a*v for a,v in zip(c[:6],x))==1 for c in cc)
 if not any(x):assert n==0;continue
 hist[n]+=1
 if n<11:nativeloss.append((tuple(i+1 for i,v in enumerate(x)if v),11-n))
assert hist=={10:3,11:40,12:20}and {s for s,d in nativeloss}=={(1,),(2,),(1,2)};print('PASS native upper: 27 origin-avoiding hyperplanes; 63 cover counts',dict(sorted(hist.items())),'D =',sum(d for s,d in nativeloss),'losses',nativeloss)
