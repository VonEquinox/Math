"""Two concurrent dense, one small concurrent, one transverse dense; m=3.
Global shape-cap and exact W20 eight-shape saturation over actual Qphi graphs."""
from replay_common import *
import json
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
K=[(1<<x)^(1<<y)for x,y in K]
def flood(f,j):
    x=1<<j;y=0
    while x!=y:
        y=x
        for k in bits(f):
            if K[k]&x:x|=K[k]
    return x
@lru_cache(None)
def profiles(f):
    C=[];B=[];U=63
    while U:
        k=(U&-U).bit_length()-1;p=flood(f,k);C.append(p);U&=~p
    for j in bits(f):
        k=(K[j]&-K[j]).bit_length()-1;T=flood(f^(1<<j),k)
        if K[j]&~T:B.append(T)
    return tuple(C),tuple(B)
def rank(V):
    U=[0]*6
    for e in V:
        x=[int(e>>j&1)for j in range(6)]
        for i,v in enumerate(x):
            if not x[i]:continue
            if not U[i]:U[i]=x;break
            x=[a*U[i][i]-x[i]*b for a,b in zip(x,U[i])]
    return sum(isinstance(u,list)for u in U)
@lru_cache(None)
def coflow(A,B,S):
    C=set();D=set()
    for k in (A,B,S):
        a,b=profiles(k);C.update(a);D.update(b)
    c=rank(C)
    return all(rank((*C,x))>c for x in D)
p=(R/'t10_four_singleton_w20_saturated.py').read_text()
g={**globals()};exec(p[p.index('from native_global'):p.index('def canon')],g)
E0,Z0=g['E'],g['Z'];known=g['sets'];Vt=g['Vt'];b0=g['b0'];Vs=g['Vs']
E=tuple(mask(e)for e in E0)
U=tuple(g['Vs'][i]for i in b0)
D=[]
ALL=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
cap=defaultdict(set)
Js=[]
for e,z,n in ALL:
    w=n[0][-1]
    if w not in (20,22):continue
    q={j for j,a in Counter(j for a in e for j in a).items()if a>=2}
    e=tuple(mask(k)for k in e)
    F=[[sum(x&j==x for x in e)for j in map(mask,combinations(q,m))]for m in range(9)]
    for m in (6,7,8):
        cap[w,m].add(max(max(F[k])+m-k for k in range(m+1)))
    if e==E:Js=[(mask(j),mask(i for i,k in enumerate(E)if k&mask(j)==k))for j in combinations(q,8)if sum(k&mask(j)==k for k in E)>=11]
assert len(Js)==6 and all(F.bit_count()==11 for J,F in Js)
assert max(cap[20,6])<11 and max(cap[20,7])<11 and max(cap[22,7])<11
assert max(cap[20,8])==11
print('all exact chart W20 W22 geometry caps',dict(cap),flush=True)
X=json.loads((R/'t10_concurrent_large_m3_canonical.json').read_text())
PG=Counter();surv={}
Fmask=lambda g:mask(g)
def union(g):
    u=0
    for j in bits(g):u|=E[j]
    return u
def square(g,b):
    for t in combinations(bits(g),4):
        U=Counter(i for j in t for i in bits(E[j]))
        if b in U and len(U)==4 and set(U.values())=={2}:
            extra=g^mask(t)
            if not extra or E[next(bits(extra))]>>b&1:return True
    return False
def cand(sh):return [(J,F,b)for J,F in Js for b in U if J>>b&1]
def kcap(g,b,sh):
    sz=g.bit_count()
    if (union(g)&~(1<<b)).bit_count()>sh:return False
    return sz<=sh or (sh>=3 and square(g,b))
def chart_saturated(n,a,c,h,sh):
    key=tuple(sh)
    if key in surv:return surv[key]
    out=[]
    for J,F,b in cand(sh):
      for ss in (1,2):
       for sg in combinations(bits(F),ss):
        S0=mask(sg)
        if not kcap(S0,b,2):continue
        if not S0:continue
        remain=F^S0
        for st in range(3,min(5,sh[2]+1)+1):
         if remain.bit_count()-st<6:continue
         for gg in combinations(bits(remain),st):
          T0=mask(gg)
          if T0 not in known or profiles(T0)[1]or not kcap(T0,b,sh[2]):continue
          both=remain^T0
          for sa in range(3,min(5,sh[0]+1)+1):
           sb=both.bit_count()-sa
           if sb<3 or sb>min(5,sh[1]+1):continue
           for aa in combinations(bits(both),sa):
            A0=mask(aa);B0=both^A0
            PG['true pure T, common groups attempted']+=1
            if A0 not in known or B0 not in known or not kcap(A0,b,sh[0])or not kcap(B0,b,sh[1]):continue
            if not coflow(A0,B0,S0):continue
            mA=union(A0)&~(1<<b);mB=union(B0)&~(1<<b);mS=union(S0)&~(1<<b)
            if sh[0]==3 and (mS&~mA):continue
            if sh[1]==3 and (mS&~mB):continue
            if sh[0]==3 and sh[1]==3 and (mA&mB).bit_count()<2:continue
            PG['after necessary common flow and shared shorts']+=1
            out.append((A0,B0,T0,S0,b))
    surv[key]=out
    print('eight-shape saturated profile',key,'physical families',len(out),flush=True)
    return out
left=[];cc=Counter()
for n,a,c,H0,s0 in X:
    m=sum(bool(x)for x in H0)+1
    if m<=7:
        assert all(max(cap[w,m])<11 for w in (20,22)if n+1>=w)
        cc[n,'capacity-7']+=1;continue
    if m==8 and n==19:
        if not chart_saturated(n,a,c,H0,s0):
            cc[n,'saturation-8']+=1;continue
    left.append((n,a,c,H0,s0));cc[n,'remaining']+=1
print('source saturation counters',dict(PG))
print('remaining after width and saturated physical coflow',dict(cc))
(R/'t10_concurrent_large_m3_after_saturations.json').write_text(json.dumps(left,separators=(',',':'))+'\n')
(R/'t10_concurrent_large_m3_eight_saturation.json').write_text(json.dumps([[list(k),v]for k,v in sorted(surv.items())],separators=(',',':'))+'\n')
