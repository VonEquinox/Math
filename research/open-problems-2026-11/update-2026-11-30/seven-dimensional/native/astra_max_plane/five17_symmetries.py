from five17_raw_template_library import get0
from itertools import permutations
from collections import Counter
import numpy as np
L,R=get0();idx={h:j for j,h in enumerate(L)};Q=[]
for p in permutations(range(6)):Q.append(np.array([idx[(d,*[a[j]for j in p])]for d,*a in L],dtype=np.uint8))
T=set(a.tobytes()for a in R);st=Counter()
while T:
 s=np.frombuffer(min(T),dtype=np.uint8);o={np.sort(q[s]).tobytes()for q in Q};T-=o;st[720//len(o)]+=1
print('unmarked isomorphism classes',sum(st.values()),'by stabilizer',st)
