"""Direct residue sum on literal words (not just equality of ranks), including
Hasse order >= characteristic. Missing Jacobian provides a negative control.
"""
import itertools,random,numpy as np,math
import verify_guardo_first_jumps as g
import verify_guardo_multipuncture as h
import verify_white_jet_dual as w
rng=random.Random(9122)
def jac(r,fs,x):
 J=[]
 for lines in fs:
  vals=[r.lin(x,l) for l in lines]
  J.append([sum((int(l[j])*r.prod(vals[:i]+vals[i+1:]) for i,l in enumerate(lines)),r.const(0))%w.p for j in range(r.n)])
 d=r.const(0)
 for perm in itertools.permutations(range(r.n)):
  sg=(-1)**sum(perm[i]>perm[j] for i in range(r.n) for j in range(i+1,r.n));d=(d+sg*r.prod([J[i][j] for i,j in enumerate(perm)]))%w.p
 return d
def recip(r,v):
 c=pow(int(v[0]),-1,w.p);a=r.const(c)
 for i in range(r.m):a=r.mul(a,2*r.one-r.mul(v,a))%w.p
 assert np.array_equal(r.mul(v,a),r.one);return a
def verify(p,axes,m):
 g.P=h.P=w.p=p
 fs,X=w.sample(axes);r=w.Ring(len(axes),m);xs=[r.inverse(fs,P) for P in X];maxd=sum(axes)-len(axes)-1+max(axes)*(m-1)
 ts=[r.cachemon(x,maxd+1) for x in xs];J=[recip(r,jac(r,fs,x)) for x in xs];neg=0;num=0
 for D in range(maxd+2):
  A=r.rows(axes,D,ts);bases=w.basis(len(axes),D)
  for _ in range(3):
   cs=[rng.randrange(p) for ex in bases];u=[sum((c*t[e] for c,e in zip(cs,bases)),r.const(0))%p for t in ts]
   raw=A.astype('int64')@np.concatenate(u)%p;v=np.concatenate([r.mul(a,b) for a,b in zip(u,J)]);checked=A.astype('int64')@v%p
   assert not np.any(checked),(p,axes,m,D);neg+=int(np.any(raw));num+=1
 print('F',p,'axes',axes,'m',m,'raw words',num,'without J failed',neg,flush=True)
 return num,neg
if __name__=='__main__':
 vals=[verify(*a) for a in [(2,(2,2),4),(3,(2,2),4),(5,(2,3),4),(7,(2,2,2),3),(1009,(3,4),3),(1009,(2,2,3),3)]]
 print('PASS',tuple(map(sum,zip(*vals))),'actual field-dependent residue checks / negative-control failures',flush=True)
