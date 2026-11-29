"""Independent literal truncated ring gauge coefficients over small fields."""
import numpy as np, random
import verify_white_jet_dual as w
from verify_white_residue_weights import recip
rng=random.Random(584273);tot=0
for p in (2,3,5,7,1009):
 w.p=p
 for n in (1,2,3):
  for m in range(1,7):
   A=w.Ring(n,m);top=np.array([i for i,h in enumerate(A.sh) if sum(h)==m-1]);N=A.N;deg=np.array([sum(h) for h in A.sh])
   for _ in range(4):
    U=np.array([rng.randrange(p) for _ in range(N)],dtype=np.int64);U[0]=rng.randrange(1,p);iv=recip(A,U);Euler=U*deg%p;factor=(A.one+A.mul(Euler,iv))%p
    us=[A.one]
    for i in range(m-1):us.append(A.mul(us[-1],iv))
    for j,alpha in enumerate(A.sh):
     # Pull back literal coefficient of s^alpha against the Jacobian-adjusted functional.
     z=A.mul(A.mono(alpha),A.mul(us[m-1-sum(alpha)],factor))
     assert np.array_equal(z[top],(top==j).astype(np.int64)),(p,n,m,alpha)
     tot+=len(top)
 print('p',p,'cumulative top-row basis coefficients',tot,flush=True)
print('PASS',tot,'literal coefficients, including m>p.',flush=True)
