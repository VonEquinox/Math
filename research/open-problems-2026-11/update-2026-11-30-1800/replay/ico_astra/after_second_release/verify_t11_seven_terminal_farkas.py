"""Independent exact Farkas certificate for one physical seven-hull final branch.
The optional floating LP only suggests a sparse certificate; every coefficient is verified exactly."""
from replay_common import *
from fractions import Fraction
import json
q=44581380;f=33184
facets=(541184,8929284,10502656,36176388,41943044,44040192)
J=tuple(bits(q));C=ref(S[::-1])[0];V=[tuple(x[i]for i in C[::-1])for x in S]
def cofactor(a,b,c,I0):
 i,j,k=I0
 return sumq((mul(a[i],sub(mul(b[j],c[k]),mul(b[k],c[j]))),mul(a[j],sub(mul(b[k],c[i]),mul(b[i],c[k]))),mul(a[k],sub(mul(b[i],c[j]),mul(b[j],c[i])))))
X={}
for i,L in enumerate(facets):
 ps=[V[j]for j in reversed(list(bits(L)))]
 Y=[mul((1 if k%2==0 else -1,0),cofactor(*ps[:3],tuple(i for i in range(4)if i!=k)))for k in range(4)]
 assert any(t!=O for t in Y)and all(dot(x,Y)==O for x in ps)
 Z=[dot(V[j],Y)for j in J]
 D=next(v for v in Z if v!=O)
 X[i]=tuple(div(x,D)for x in Z)
 assert all((x==O)==(L>>j&1!=0) and sign(x)>=0 for x,j in zip(X[i],J))
P0=[]
for r in range(32):
 for i,G in X.items():
  if all(Smat[r][j]!=O for j,v in zip(J,G)if v!=O):
   P0.append((r,i))
M=[];b=[];P1=[]
for r in range(32):
 for t,j in enumerate(J):
  M.append(tuple(X[i][t]if r==v else O for v,i in P0));b.append(Smat[r][j]);P1.append((0,r,j))
for j,a in enumerate(A):
 if f>>j&1:continue
 for i0 in range(6):
  M.append(tuple((a[r],0)if i==i0 else O for r,i in P0));b.append(O);P1.append((1,j,i0))
def exact_check(cert):
 w=tuple((tuple(x),tuple(Fraction(v)for v in z))for x,z in cert)
 Y=tuple((P1.index(p),v)for p,v in w)
 assert len({j for j,v in Y})==len(Y)
 d=sumq(mul(v,b[j])for j,v in Y)
 c=[sumq(mul(v,M[j][k])for j,v in Y)for k in range(len(P0))]
 assert sign(d)<0 and all(sign(x)>=0 for x in c)
 print('PASS exact terminal Farkas: source inputs independent reverse golden basis, literals',len(Y),'untrimmed nonnegative variables',len(c),'positive LHS coefficients',sum(sign(v)>0 for v in c),'negative RHS pair',d,flush=True)
 return d,c
if '--build' in sys.argv:
 import numpy as np
 from scipy.optimize import linprog
 t=np.array([[val(x)for x in r]for r in M]);bb=np.array([val(x)for x in b])
 # Minimize total absolute multiplier to find a small, sparse dual point.
 d=np.ones(2*len(M))
 cv=linprog(d,A_eq=np.array([np.r_[bb,-bb]]),b_eq=[-1],A_ub=np.c_[-t.T,t.T],b_ub=np.zeros(len(P0)),bounds=(0,None),method="highs")
 assert cv.success
 r=cv.x[:len(M)]-cv.x[len(M):]
 active=[i for i,z in enumerate(r@t)if abs(z)<1e-7]
 B=[i for i,v in enumerate(r)if abs(v)>1e-7];print('sparse numeric Farkas direction size',len(B),'binding columns',len(active),flush=True)
 E=[[*(M[j][i]for j in B),O]for i in active]+[[*(b[j]for j in B),(-1,0)]]
 p,L=ref(E);assert len(B)not in p
 w=[O]*len(B)
 for i in range(len(B)):
  if i not in p:w[i]=(Fraction(float(r[B[i]])).limit_denominator(10**8),0)
 for k,z in zip(p,L):w[k]=sub(z[-1],sumq(mul(z[i],w[i])for i in range(len(B))if i not in p))
 cert=[(P1[j],[str(a),str(b)])for j,(a,b)in zip(B,w)if (a,b)!=O]
 exact_check(cert)
 (P/'t11_seven_terminal_farkas.json').write_text(json.dumps(cert,separators=(',',':'))+'\n')
else:
 exact_check(json.loads((P/'t11_seven_terminal_farkas.json').read_text()))
