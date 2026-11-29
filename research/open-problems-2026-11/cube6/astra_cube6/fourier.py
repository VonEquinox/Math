from core import *
T=[t for s in [0,2,4,6] for t in combinations(range(7),s)]
W=np.array([[(-1)**len(set(t)&set(s)) for s in S] for t in T],int)
F=W@A
types=( (5,), (1,4), (2,3), (1,1,3), (1,2,2), (1,1,1,2), (1,1,1,1,1))
typeb=np.array([types.index(tuple(sorted(v for v in b if v))) for b in B])
def desc(t,b):return tuple(sorted(b[i] for i in t))
if __name__=='__main__':
 for ti,v in enumerate(types):
  j=list(typeb).index(ti);b=B[j]
  print('type',v,'b',b,'walsh-6 by omitted b:',{b[next(iter(set(range(7))-set(t)))]:F[i,j] for i,t in enumerate(T) if len(t)==6})
  print('walsh-4',sorted({(desc(t,b),int(F[i,j])) for i,t in enumerate(T) if len(t)==4}))
 print('CANDS',int(np.max(F)),int(np.min(F)))
