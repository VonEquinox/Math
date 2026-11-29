"""All 35 points of an explicit Q quintic-septic are provably distinct and real.
A sign change in each of 30 fixed intervals on the univariate resultant divided
by the five known white x roots, plus exact fiber gcd at those five, certifies
all 35. No real-root claim is taken from a floating point root finder.
"""
import sympy as S, math,random
x,y,t=S.symbols('x y t');Q=S.Rational
T=list(range(1,6));K=y-x*x;P=y-2*x+1;V=(y-5*x+6)*(y-9*x+20)
H=math.prod(y-Q(i,257) for i in range(5));s=math.prod(t-i for i in T)
rng=random.Random(874905);p=1009
for at in range(16):
 A=-1000+sum(rng.randrange(-3,4)*x**i*y**j for i in range(4) for j in range(4-i));delta=Q(1,10**6)
 C=S.Poly(P*V*V+delta*K*A,x,y).clear_denoms(convert=True)[1];cx=C.as_expr()
 cmod=S.Poly(cx,x,y,modulus=p); c=cmod.as_expr()
 top=S.Poly(sum(int(z)*x**i for (i,j),z in cmod.terms() if i+j==5),x,modulus=p)
 if top.degree()!=5 or S.gcd(top,top.diff()).degree():continue
 if list(S.groebner([c,S.diff(c,x),S.diff(c,y)],x,y,modulus=p,order='grevlex'))!=[1]:continue
 if not all(S.diff(cx,y).subs({x:i,y:i*i})!=0 for i in T):continue
 break
else:raise RuntimeError('no smooth projective quintic')
print('C integer primitive from P V^2+(y-x^2)*A / 10^6, A=',A,'p-smooth',p,flush=True)
# Simple real middle-target branches at eta=0 after dividing out the fixed T.
candidates=[]
for c0 in [Q(i,257) for i in range(5)]:
 f=S.Poly(cx.subs(y,c0),x); iv=f.intervals(eps=Q(1,10**12));assert len(iv)==5 and all(v==1 for _,v in iv),iv
 candidates += [sum(z)/2 for z,_ in iv]
candidates+=T;candidates.sort();assert len(set(candidates))==30
boundary=[S.floor(candidates[0])-1]+[(a+b)/2 for a,b in zip(candidates,candidates[1:])]+[S.ceiling(candidates[-1])+1]
# F at T has dF=F_y dK. For a fixed G1 that lifts s(t)v(t),
# the constant residue condition is sum_i v(i)/(F_y(i)*s'(i))=0.
tv=[1,1,1,1,-4];sp1=S.diff(s,t);cys=[S.diff(cx,y).subs({x:i,y:i*i}) for i in T]
vv=[d*sp1.subs(t,i)*v for d,i,v in zip(cys,T,tv)]
v0=S.interpolate(list(zip(T,vv)),t);assert sum(vv[i]/(cys[i]*sp1.subs(t,T[i])) for i in range(5))==0
sv=S.Poly(s*v0,t);G1=sum(k*x**(j%2)*y**(j//2) for (j,),k in sv.terms());assert S.expand(G1.subs({x:t,y:t*t})-sv.as_expr())==0
Pwhite=S.Poly(math.prod(x-i for i in T),x)
for e in (8,12,16,20,24,30,40):
 eta=Q(1,10**e);G=S.Poly(K*H+eta*G1,x,y).clear_denoms(convert=True)[1].primitive()[1];gx=G.as_expr()
 rr=S.Poly(S.resultant(cx,gx,y),x);rr=rr.primitive()[1];qr,rem=rr.div(Pwhite)
 assert rem.is_zero
 signs=[S.sign(qr.eval(v)) for v in boundary];cross=sum(a*b<0 for a,b in zip(map(int,signs),map(int,signs[1:])))
 print('epsilon=10^-',e,'resultant degree',rr.degree(),'residual 30 sign changes',cross,flush=True)
 if cross!=30:continue
 assert qr.degree()==30 and all(qr.eval(i)!=0 for i in T)
 for i in T:
  gap=S.gcd(S.Poly(cx.subs(x,i),y),S.Poly(gx.subs(x,i),y)).monic();assert gap==S.Poly(y-i*i,y,domain='QQ')
 print('signs',''.join('+' if z==1 else '-' for z in signs),'max integer resultant coefficient digits',max(len(str(abs(int(z)))) for z in rr.all_coeffs()),flush=True)
 print('all 35 affine points real and transverse by degree, 5 real white and 30 real red; direct residue over Q exactly zero',flush=True)
 print('quantities:',C.total_degree(),G.total_degree(),'v=',v0,flush=True);break
else:raise RuntimeError('needs smaller perturbation')
