"""Deterministic integral ordinary-curve coefficient instance (no deps)."""
import random,sys
a=int(sys.argv[1]); m=a*a-a-1;p=251;R=random.Random(721)
print(a,m,p)
for d in range(2,a+1):
 for i in range(d+1):print(R.randrange(p),R.randrange(p))
