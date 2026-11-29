"""Second native hyperplane restriction via genuine Taylor arithmetic to order four.
Recover the 42-dimensional mod-173 trace code in the small symmetric ternary J of degree 45.
The interpolation and holdouts here are diagnostics for all stored sampled vectors.
The companion full-coefficient witness verifier already proves one true solution."""
import numpy as np,sys,math,random,functools,itertools
from four_79_fixed_factor import p,N,D,S,weights,bs,sub,inv,native,lower_coefs
from five_centered_kernel import tail_kernel
R=5;one=np.array([1,0,0,0,0],dtype='int64');zero=one*0
def mul(A,B):
 # broadcast leading axes; last dimension is truncated Taylor series
 a=np.broadcast_shapes(A.shape[:-1],B.shape[:-1]);C=np.empty(a+(R,),dtype='int64')
 for i in range(R):C[...,i]=sum(A[...,j]*B[...,i-j] for j in range(i+1))%p
 return C
def power(A,n):
 Q=one
 while n:
  if n&1:Q=mul(Q,A)
  n//=2
  if n:A=mul(A,A)
 return Q
def inverse(A):
 B=zero.copy();B[0]=inv[int(A[0])]
 for t in range(1,R):B[t]=-sum(A[j]*B[t-j] for j in range(1,t+1))*B[0]%p
 return B
def pp(A,n):
 Q=[one]
 for k in range(n):Q.append(mul(Q[-1],A))
 return np.stack(Q)
def tay(a,b,c,d):
 u=np.array([a,-a,b,c,d])[:,None]*one[None,:]%p;u[1,1]=1
 squares=mul(u,u);B=squares.sum(axis=0)*inv[5]%p
 t=(one[None,:]-mul(squares,inverse(B)))*inv[4]%p
 e=[one.copy()]+[zero.copy() for _ in range(5)]
 for s in t:
  for j in range(5,0,-1):e[j]=(e[j]+mul(s,e[j-1]))%p
 assert not any(e[1])
 f=np.broadcast_to(one,(len(S),R))
 for j in range(4):
  T=pp(e[j+2],int(S[:,j].max()));f=mul(f,T[S[:,j]])
 tab=[bs[:,None]*pp(v,N)%p for v in t]
 base=np.zeros((N+1,R),dtype='int64');base[0,0]=1;H={0:base};U={0:one};BP=pp(B,N);W=np.zeros((N+1,R),dtype='int64')
 for m in range(32):
  if m:
   j=(m&-m).bit_length()-1;pr=m^(1<<j);U[m]=mul(U[pr],u[j]);h=np.empty_like(base)
   for w in range(R):h[:,w]=sum(np.convolve(H[pr][:,r],tab[j][:,w-r])[:N+1] for r in range(w+1))%p
   H[m]=h
  if m in sub:
   l=(D-m.bit_count())//2;W[:l+1]=(W[:l+1]+mul(mul(U[m],BP[l]),np.cumsum(H[m][:l+1],axis=0,dtype='int64')[::-1]%p))%p
 return np.sum(f*W[weights,::-1],axis=1)%p
def run(K,n=265):
 rng=random.Random(1395244);jsh=[(45-2*b-3*c,b,c) for c in range(16) for b in range((45-3*c)//2+1)];U=[];Z=[];filt=0
 while len(U)<n:
  a,b,c,d=[rng.randrange(1,p) for _ in range(4)];v=[a,-a,b,c,d];u=[(x*x-a*a)%p for x in v[2:]];sig=[sum(u)%p,(u[0]*u[1]+u[0]*u[2]+u[1]*u[2])%p,math.prod(u)%p]
  fac=math.prod((v[i]+v[j])**4 for i,j in itertools.combinations(range(5),2) if (i,j)!=(0,1))*math.prod((x-y)**4 for x,y in itertools.combinations(v[2:],2))*math.prod((x-y)**2 for x,y in itertools.combinations(u,2))%p
  if not (fac and sum(x*x for x in v)%p):continue
  r=tay(a,b,c,d);y=r.astype('float64')@K.astype('float64');filt+=1
  if len(U)<2:
   g=[i for i in range(p) if (sum(x*x for x in v)+(i-a)**2-a*a)%p][:D+1];L=lower_coefs(g,5)[4];old=np.stack([native((a,(i-a)%p,b,c,d)) for i in g]);assert np.array_equal(L@old%p,r)
  jv=y.astype('int64')*inv[fac]%p;Z.append(jv);U.append([math.prod(pow(x,i,p) for x,i in zip(sig,t))%p for t in jsh])
  if len(U)%40==0:print('native jets',len(U),flush=True)
 A=np.array(U,dtype='int32');Y=np.array(Z,dtype='int32');ker,_,free=tail_kernel(np.hstack((A,Y)),p)
 print('J monomials,shape,rank/extra',len(jsh),A.shape,'all observed trace-kernel projdim',ker.shape[1],flush=True)
 assert ker.shape[1]==42 and free==list(range(len(jsh),len(jsh)+42))
 C=(-ker[:len(jsh)])%p;assert np.all(A.astype('int64')@C%p==Y)
 import sympy as sp
 x,y=sp.symbols('x y');G=sp.Poly(0,x,y,modulus=p)
 for j in range(4):
  f=sp.Poly.from_dict({(b,c):int(v) for (_,b,c),v in zip(jsh,C[:,j]) if v},(x,y),modulus=p)
  G=sp.gcd(G,f)
 print('common gcd of first four trace columns on e1=1, degree=',G.total_degree(),'dict',G.as_dict(),flush=True)
 V=np.any(C!=0,axis=1);print('least e1/e2/e3 degrees',np.array(jsh)[V].min(axis=0),'nonzero support count',sum(V))
 np.savez_compressed('astra_max_plane/certificate_examples/four_79_ternary_trace_mod173.npz',J=C,exps=np.array(jsh,dtype='int32'))
if __name__=='__main__':run(np.load(sys.argv[1])['K'],int(sys.argv[2]) if len(sys.argv)>2 else 265)
