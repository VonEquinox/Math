"""Direct checks with six exact rows and physical powers computed *before* the true
projection. 4J3 and the eliminating first derivative for (3^4,2,1), not just raw slope arithmetic."""
exec(open(__file__.replace('verify_six_five_high_small_derivatives','verify_six_shared_pair_repair')).read().split('for case in range(14):')[0])
from sympy import Rational
for case in range(10):
  b=case%2; alpha=(case//2)%2;beta=(case//4)%2
  B1=c(sum(rnd.randrange(-3,4)*x for x in Y)); B2=c(sum(rnd.randrange(-3,4)*x for x in Y))
  U=q(X[0]+B1.as_expr());V=(2*b-1)*U+q(X[1]-Y[0]+4*B2.as_expr())
  # True double pivot t=-B1; u=x-4B2. This does not commute with physical powers.
  def pr(F0):
    o=c()
    for (i,j,k,l,m),v in F0.terms():o+=(-B1)**i*(c(Y[0])-4*B2)**j*c(Y[0]**k*Y[1]**l*Y[2]**m).mul_ground(v)
    return o
  dX=lambda F0:8*(F0.diff(X[0])+(1-2*b)*F0.diff(X[1]));dZ=lambda F0:8*F0.diff(X[1])
  T=(1+2*alpha)*U+2*beta*V+4*lin();J=half(half(T));X0=half(half(half(U)));Z=half(half(half(V)))
  for eliminate in (False,True):
    M=(U if case%2 else V)+2*lin() if eliminate else lin();L=half(M);h=lin()
    E1=-T+2*V+4*lin();E2=2*(U+V)+4*lin();F1=h-J-E2;F2=h-J-E1;rows=[X0,F1-X0,Z,F2-Z,L,J-L]
    jet=j3(rows,h);Q=half(pr(A(U,2)));QB=half(pr(A(V,2)))
    j=pr(J);p=pr(h);w=pr(M);f=p+j
    assert even(4*pr(jet)-(f*(Q+QB)+p*w*w+w*Q))
    if eliminate:
      C=[dX(i).LC() for i in rows];K=[dZ(i).LC() for i in rows]
      e2=lambda s:sum(i*j for i,j in combinations(s,2))
      I=sum(C)*sum(K)-sum(i*j for i,j in zip(C,K))
      delta=4*e2(C)*e2(K)-I*I
      assert int(delta)%16==8 and all(i.q==1 for i in C+K)
      dxz=pr(dX(jet).mul_ground(e2(K))-dZ(jet).mul_ground(I/2))
      assert even(dxz-Q)
print('PASS: 20 direct physical true-pivot cubic jets, 10 two-direction derivative eliminations, Δ≡8 mod16 in every case.')
