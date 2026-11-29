"""Explicit exact genuine-failure subsets in the hard original 9-axis / 7 geometric triples cases. Before contracting and forbidding an isolated native nonzero we specify the exact failure set. Afterwards each surviving exact set is covered by a maximal-relaxation native test which forces only a REQUIRED subset, never false zeros. Remove inclusion-dominated conditions and quotient only actual swaps of the same-oriented duplicate slots."""
from nine_seven_pending import *
from pathlib import Path
import inspect
import nine_seven_source_contractions as c
def prep(k):
 files=O/f'pending{k}.json';P=set(map(int,json.loads(files.read_text())));src=inspect.getsource(c.run);src=src.replace('result={};cnt=Counter()','result={};cnt=Counter();extra={}')
 src=src.replace('G=[n//2','\n  if i not in required:continue\n  good0=[];G=[n//2');src=src.replace("cnt0[status or 'survive']+=1","cnt0[status or 'survive']+=1\n    if not status:good0.append(frozenset(SM[j]for j in f))");src=src[:src.index(" (O/f'contract{k}.json').write_text")].replace("  if 'survive'not in cnt0:","  extra[i]=good0\n  if 'survive'not in cnt0:")+' return extra\n';ns={'required':P};exec(src,c.__dict__|ns,ns);S=ns['run'](k);assert P==set(S)
 N=json.load(gzip.open(O/f'input{k}.json.gz','rt'));R={};counts=Counter()
 for i,_,Nn,_,*v in N:
  if i in R or i not in P:continue
  q=v[0].split();C=list(map(int,q[2:2+Nn]));gnum=int(q[2+Nn]);assert gnum==2;sw=[list(map(int,f.split()))for f in v[1:3]];s0=set(sum(1<<C.index(u)for u in item)for item in S[i])
  u={m for m in s0 if not any(e!=m and(e&m)==e for e in s0)};minsize=len(u);cur=u.copy();marks=[]
  while cur:
   t=min(cur);G0={t};old=set()
   while old!=G0:
    old=G0.copy()
    for x in old:
     for perm in sw:G0.add(sum(1<<perm[j]for j in range(Nn)if x>>j&1))
   assert G0<=cur;cur-=G0;marks.append(t)
  assert all(any(m&z==m for m in u)for z in s0);R[i]=[]
  for m in marks:
   vv=v.copy();vv[0]=f'true{k}_{i}_{m} '+' '.join(v[0].split()[1:]);R[i].append([m,*vv])
  counts[(len(s0),minsize,len(marks))]+=1
 assert P==set(R);f0=O/f'hardtrue{k}.json.gz'
 with gzip.open(f0,'wt')as f:json.dump(R,f,separators=(',',':'))
 print('PASS explicit admissible exact failure-set coverage over',k,len(R),'pending original sources, true positive required masks after atomic actual-slot swaps',sum(map(len,R.values())),'counts',dict(counts),flush=True)
def run(k,j,st,cap):
 T=json.load(gzip.open(O/f'hardtrue{k}.json.gz','rt'));P={int(a):v for a,v in T.items()}
 H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=O/f'hardtrue{k}_{j}.log';fin={v.split()[0]for v in dest.read_text().splitlines()if v.split()and v.split()[-1]=='NONE'}if dest.exists()else set()
 Q=sorted(P,key=lambda a:(len(P[a]),-min(m.bit_count()for m,*x in P[a]),a));Q=[a for ii,a in enumerate(Q)if ii%st==j]
 with dest.open('a')as f:
  for i in Q:
   b=[v for m,*v in P[i]if v[0].split()[0]not in fin]
   if not b:continue
   p=subprocess.run([Path('/tmp/ico9sixpure/reverseNative'),str(cap),'8'],input='\n'.join(H+[str(len(b))]+[l for v in b for l in v])+'\n',text=True,stdout=f,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
if __name__=='__main__':
 if len(sys.argv)==2:prep(int(sys.argv[1]))
 else:run(*map(int,sys.argv[1:]))
