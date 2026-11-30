import itertools,json,pathlib,random,sys
sys.path.insert(0,'ico_mining')
from construct_ico import mul,sub
P=pathlib.Path('/tmp/root_m7_native_audit');P.mkdir(exist_ok=True)
D=json.load(open('ico_mining/ico_exact.json'));S=D['S']
s=lambda z:tuple(z)
Z=[];mine=[]
for v in range(30):
 I=[i for i in range(32)if not any(S[i][v])]
 assert len(I)==4
 Z.append(sum(1<<i for i in I))
 def det(R,C):
  a,b,c,d,e,f,g,h,i=(s(S[r][q])for r in R for q in C)
  u=mul(a,sub(mul(e,i),mul(f,h)));w=mul(b,sub(mul(d,i),mul(f,g)));x=mul(c,sub(mul(d,h),mul(e,g)))
  return sub(sub(u,w),(-x[0],-x[1]))
 r=next((R,C,det(R,C))for R in itertools.combinations(I,3)for C in itertools.combinations(range(30),3)if det(R,C)!=(0,0))
 mine.append(r)
assert len(set(Z))==30
pent=sum(1<<i for i,r in enumerate(S)if sum(not any(x)for x in r)==5)
prng=random.Random(20261130);tests=[]
with (P/'synthetic.in').open('w')as fo:
 print(pent,*Z,file=fo)
 for j in range(26):
  L=list(range(32));prng.shuffle(L)
  A={sum(1<<L[k]for k in range(32)if z>>k&1)for z in Z}
  if j<20:
   for _ in range(j+1):A.add(sum(1<<u for u in prng.sample(range(32),4)))
   tests.append(True)
  else:
   A=set(sorted(A)[:29]);tests.append(False)
  print(j,(1<<32)-1,len(A),*sorted(A),file=fo)
(P/'expected.json').write_text(json.dumps({'native3x3qphi':mine,'syntheticCaseExpected':tests},separators=(',',':')))
print('30 nonzero exact 3x3 minors and 26 synthetic controls prepared')
