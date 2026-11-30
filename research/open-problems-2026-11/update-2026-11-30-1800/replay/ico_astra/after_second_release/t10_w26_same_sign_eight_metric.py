
"""W26 moving true slope charts: exact pair-line obstruction from polynomial
minors, admissible open regions and real Sturm counts in Q(phi)."""
from t10_w26_physical_formula import *
from itertools import combinations, permutations
import json
WROWS=tuple(B)
baseperm=[[p,(-1)**sum(p[i]>p[j]for i in range(4)for j in range(i+1,4))]for p in permutations(range(4))]
def clean(p):
    n=len(p)
    while n and p[n-1]==O:n-=1
    return tuple(p[:n])
def plusp(a,b):
    return clean([sumq((a[i]if i<len(a)else O,b[i]if i<len(b)else O))for i in range(max(len(a),len(b)))])
def negp(a):return tuple(neg(x)for x in a)
def timesp(a,b):
    if not a or not b:return ()
    c=[O]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x==O:continue
        for j,y in enumerate(b):
            if y!=O:c[i+j]=sumq((c[i+j],mul(x,y)))
    return clean(c)
def monic(a):return tuple(div(x,a[-1])for x in a)
def rem(a,b):
    a=list(a)
    while len(a)>=len(b):
        j=len(a)-len(b)
        h=div(a[-1],b[-1])
        for i,w in enumerate(b):a[i+j]=sub(a[i+j],mul(h,w))
        a=list(clean(a))
    return tuple(a)
def gcdp(a,b):
    while b:a,b=b,rem(a,b)
    return monic(a)if a else ()
def detp(cols,rows):
    answer=()
    for P,s in baseperm:
        K=(I,)
        for i,j in enumerate(P):
            K=timesp(K,cols[i][rows[j]])
            if not K:break
        if K:answer=plusp(answer,K if s>0 else negp(K))
    return answer
def derivative(p):
    return tuple(mul((Q(i),Q(0)),a)for i,a in enumerate(p)if i)
def valp(p,x):
    a=O
    for k in reversed(p):a=sumq((mul(a,x),k))
    return a
def sgnendpoint(p,x,d):
    if x is None:return sign(p[-1])*(1 if d<0 else (-1)**(len(p)-1))
    m=1
    while True:
        u=valp(p,x)
        if u!=O:return m*sign(u)
        p=derivative(p);m*=d
def sturm(p):
    seq=[p,derivative(p)]
    while seq[-1]:
        n=negp(rem(seq[-2],seq[-1]))
        if not n:break
        seq.append(n)
    return seq
def count_interval(p,a,b):
    st=sturm(p)
    def n(x,side):
        k=[sgnendpoint(g,x,side)for g in st]
        return sum(a*b<0 for a,b in zip(k,k[1:]))
    return n(a,1)-n(b,-1)
def common_signed(R):
    # Pair lines in R^5, using independent homogeneous multipliers.
    P=[tuple(R[j])+tuple(R[j])for j in (0,1)]
    P.extend(tuple(neg(x)for x in R[j])+(O,)*5 for j in (2,3))
    P.extend((O,)*5+tuple(neg(x)for x in R[j]) for j in (4,5))
    K=ker(list(zip(*P)))
    if not K:return False
    if len(K)>1:return True
    return all(sign(mul(x,y))<0 for x,y in zip(K[0][::2],K[0][1::2]))
def cap(x,y):
    return min((x,y),key=lambda t:0) if x==y else (x if sign(sub(x,y))<0 else y)
def low(x,y):
    return x if sign(sub(x,y))>0 else y
def ivals(pairs):
    out=[]
    for s in (1,-1):
        l=h=None;ok=True
        for a,b in pairs:
            if s<0:a,b=neg(a),neg(b)
            if b==O:
                if sign(a)<=0:ok=False;break
                continue
            r=div(neg(a),b)
            if sign(b)>0:l=r if l is None else low(l,r)
            else:h=r if h is None else cap(h,r)
        if ok and (l is None or h is None or sign(sub(h,l))>0):out.append((l,h))
    inf=any(all(sign(v)==s for _,v in pairs)for s in (1,-1))
    return out,inf
cases=sorted({(j,tuple(sorted(tuple(sorted(z))for z in p)))for j,p,_ in json.loads((R/'t10_three_axis_same_sign_eight_survivors.json').read_text())})
D=Counter();S0=[]
Geom={}
for j,p in cases:
    if j not in Geom:
        E,Z=AT[j];H0,Hs=affine(E,Z)
        sig=[None]*len(Z)
        for e in E:
            for a,s in zip(e,(I,neg(I))):
                if sig[a]is not None:assert sig[a]==s
                sig[a]=s
        sig=tuple(sig)
        PP={i:[tuple(dot(row,b)for b in H0)for row in v]for i,v in Hs.items()}
        if len(H0)==2:
            test=[v[p]for k,v in PP.items()for p in range(32)if not Z[k]>>p&1]
            Iv,pi=ivals(test)
            assert Iv or pi
        else:Iv,pi=[],False
        Geom[j]=(len(H0),PP,sig,Iv,pi)
    n,Hs,sig,Iv,pi=Geom[j]
    W=tuple(v for x in p for v in x)
    D[n,'input']+=1
    if n==1:
        M=[tuple(Hs[i][k][0]for k in WROWS)+(sig[i],)for i in W]
        if common_signed(M):D[n,'live']+=1;S0.append((j,p,'constant'))
        continue
    assert n==2
    # Infinity in this coordinate reuses beta=v1, not a limit where the
    # height row could erroneously become zero by making degree uniform.
    if pi:
        M=[tuple(Hs[i][k][1]for k in WROWS)+(sig[i],)for i in W]
        if common_signed(M):D[n,'infinity']+=1;S0.append((j,p,'infinity'))
    cols=[tuple(clean(Hs[i][k])for k in WROWS)+((sig[i],),)for i in W]
    gg=()
    for a,b in combinations(range(3),2):
        X=cols[2*a:2*a+2]+cols[2*b:2*b+2]
        for rr in combinations(range(5),4):
            g=detp(X,rr)
            if not g:continue
            gg=gcdp(gg,g)
            if len(gg)==1:break
        if len(gg)==1:break
    D[n,'all candidate minor gcd degree '+str(len(gg)-1)]+=1
    if len(gg)==1:continue
    if not gg:
        S0.append((j,p,'all pairwise minors identically zero'));D[n,'unresolved identically']+=1;continue
    roots=sum(count_interval(gg,a,b)for a,b in Iv)
    assert roots>=0
    if not roots:continue
    if len(gg)==2:
        r=div(neg(gg[0]),gg[1])
        M=[tuple(valp(Hs[i][k],r)for k in WROWS)+(sig[i],)for i in W]
        if not common_signed(M):continue
        S0.append((j,p,'finite actual signed projective concurrence',str(r)));D[n,'finite live']+=1
    else:
        S0.append((j,p,'nonlinear GCD roots in actual chamber',str(gg),roots));D[n,'unresolved nonlinear']+=1
print('exact moving W26 paired differences',dict(D),'survivors',len(S0),flush=True)
(R/'t10_w26_same_sign_eight_metric_survivors.json').write_text(json.dumps(S0,separators=(',',':'))+'\n')
