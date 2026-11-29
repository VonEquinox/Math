"""Fresh reverse-native traversal of ALL 422 signed rank/circuit sources outside four independent structural branches. True-zero sign of an outside slot at a marked failure is computed directly from an oriented chart determinant, checked independently against original minimal positive-circuit witness. No native source symmetry needed; one actually mandatory support can be anchored at physical vertex 29, by target transitivity. Source order (short reversed within each size), tie-breaks, root native origin and representative native stabilizer direction are deliberately changed. Some underlying necessary geometry is shared with primary. No timer or UNKNOWN counts."""
from pathlib import Path
from itertools import combinations,permutations
import sys,os,subprocess,gzip
h=Path(__file__).resolve().parent;D=Path('/tmp/ico9sixpure');L=h/'nine_intersect'
def get():
 import json
 A=set(json.loads((L/'triangle_pencil_candidates.json').read_text())['shape_all'])
 for k in ['square2211','square42222','square22split']:A|=set(map(int,(L/f'closed_{k}_ids.dat').read_text().split()))
 R=set(range(3387))-A;assert len(R)==422;return R
def build():
 s=(D/'trueSubset.cpp').read_text().replace('&&sz(mustNative)==11','&&sz(mustNative)>=1')
 a=s.index(' for(M z=mustNative;z;z&=z-1){int s=__builtin_ctzll(z),outer=2047^carrier[s]');b=s.index(' assert(mustNative);int anc=',a)
 s=s[:a]+''' for(int j=0;j<N;j++){int sign;cin>>sign;if(!(mustNative&bit(j)))continue;assert(sign>0&&sign!=2047&&!(sign&carrier[j]));signedSide[j]=sign;}\n'''+s[b:]
 assert s.count('chosen[t0]=a;')==1;s=s.replace('t0++){fill(un','t0++){t0=29;fill(un',1);s=s.replace('if(q>sc){anc=s;sc=q;}','if(q>=sc){anc=s;sc=q;}')
 s=s.replace('if(k<best){best=k;','if(k<=best){best=k;').replace('&&qual>value','&&qual>=value').replace('if(fix&&g[t]<t','if(fix&&g[t]>t');s=s.replace('win<=best+1','win<=best+2')
 p=D/'reverseNative.cpp';p.write_text(s);subprocess.run(['g++','-std=c++17','-O2','-I',h,p,'-o',D/'reverseNative'],check=True)
def ranks():
 return {i:list(map(int,l.split()[2:]))for i,l in enumerate((D/'rankcharts.dat').open())}
def prepare():
 R=get();ranks0=ranks();nd=[];count=0;total=0
 for l in (D/'reduced.dat').open():
  q=l.split();i,idx,_,z=map(int,q[:4]);
  if i not in R:continue
  G=[(b//2,1-2*(b%2))for b,s in enumerate(q[4])for k in range(ord(s)-97)];assert len(G)==11 and z==0
  C=sorted(map(int,q[7:]),key=lambda x:(x.bit_count(),-x));N=len(C);det={};triples=list(combinations(range(9),3));sg=ranks0[idx];grank={a:v for a,v in zip(triples,sg)}
  for a in permutations(range(9),3):
   par=sum(a[k]>a[j]for j in range(1,3)for k in range(j));det[a]=grank[tuple(sorted(a))]*(-1 if par%2 else 1)
  rk=[3 if any(not(sum(1<<u for u in t)&~m)for t in triples if grank[t])else min(m.bit_count(),2)for m in range(512)]
  S=[j for j,c in enumerate(C)if c.bit_count()<4];from collections import Counter
  stat=Counter();fl={};side=[]
  for j,c in enumerate(C):
   if j not in S:side.append(0);continue
   src=[k for k in range(11)if c>>k&1];u,v=(G[k][0]for k in src[:2]);X=[det.get((u,v,t),0)*v0 for t,v0 in G]
   carrier=sum(1<<k for k,sg0 in enumerate(X)if sg0==0);p=sum(1<<k for k,sg0 in enumerate(X)if sg0>0);m=2047^carrier^p;assert p and m and not c&~carrier
   for k in range(11):
    if carrier>>k&1:continue
    for k2 in range(k):
     if carrier>>k2&1:continue
     opp=any(c0&(2047^carrier)==(1<<k|1<<k2) for c0 in C)
     assert opp==(X[k]*X[k2]<0)
   fl[j]=carrier;stat[carrier]+=1;side.append(p)
  tag=tuple(sorted(stat.values()));mask=set(S)
  if len(S)==11:cases=[sum(1<<j for j in mask)]
  elif tag in ((1,1,2,2,2,4),(1,2,2,2,2,4)):
   cases=[sum(1<<j for j in mask if stat[fl[j]]==1)]
  else:
   assert tag==(2,2,2,2,2,2);cases=[sum(1<<j for j in S if j!=one)for one in S] # no symmetry on source at all
  dp=[(u,v)for u,v in combinations(range(11),2)if G[u]==G[v]]
  perm=[[C.index(c^((1<<u)|(1<<v))if(c>>u^c>>v)&1 else c)for c in C]for u,v in dp]
  for m in cases:
   nd.append((i,m,N,*[f'revD_{i}_{m} {N} '+' '.join(map(str,C))+f' {len(dp)}',*[' '.join(map(str,t))for t in perm],str(len(dp))+' '+' '.join(str(j)for t in dp for j in t),' '.join(map(str,[v for v,_ in G]+rk)),' '.join(map(str,side))]));total+=sum(1 for j in S if m>>j&1)
  count+=1
 assert count==len(R);import json
 with gzip.open(L/'residual422_reverse_inputs.json.gz','wt')as f:json.dump(nd,f,separators=(',',':'))
 print('PASS independent chirotope determinant vs all opposite-side witnesses; all source orbits outside the four structural exclusions',count,'unquotiented forced-source clauses',len(nd),'genuine mark anchor incidences',total,flush=True)
def run(k,n,cap):
 import json
 nd=json.load(gzip.open(L/'residual422_reverse_inputs.json.gz','rt'));head=(Path('/tmp/ico_gall30.dat')).read_text().splitlines();head=head[:3+int(head[2])];dst=L/f'residual422_reverse_{k}.log';done=set()
 if dst.exists():done={s.split()[0]for s in dst.read_text().splitlines()if s.split()and s.split()[-1]=='NONE'}
 with dst.open('a')as f:
  Q=[w for j,w in enumerate(nd)if j%n==k and w[3].split()[0]not in done];Q.sort(key=lambda w:(w[2],w[0]))
  for a in range(0,len(Q),3):
   b=Q[a:a+3];s='\n'.join(head+[str(len(b))]+[l for w in b for l in w[3:]])+'\n';subprocess.run([D/'reverseNative',str(cap),'8'],input=s,text=True,check=True,stdout=f,env=dict(os.environ,ICO_MINFAILED='11'))
def summary():
 import json
 nd=json.load(gzip.open(L/'residual422_reverse_inputs.json.gz','rt'));d={i:set()for i in get()};keys=set()
 for v in nd:d[v[0]].add(v[1]);keys.add((v[0],v[1]))
 for f in L.glob('residual422_reverse_*.log'):
  for l in f.open():
   q=l.split()
   if not q or q[-1]!='NONE':continue
   _,i,m=q[0].split('_');i,m=int(i),int(m);assert (i,m)in keys;d[i].discard(m)
 print('Verified complete original-source dictionaries',sum(not v for v in d.values()),'of 422; unresolved',len([j for j,v in d.items()if v]),'forced-source subcases outstanding',sum(map(len,d.values())))
if __name__=='__main__':
 if len(sys.argv)==1:build();prepare()
 elif sys.argv[1]=='--summary':summary()
 else:run(*map(int,sys.argv[1:]))
