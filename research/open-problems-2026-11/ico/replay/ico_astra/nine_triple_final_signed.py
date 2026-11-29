from pathlib import Path
import subprocess,sys,json,gzip,os,itertools
h=Path(__file__).resolve().parent;O=h/'nine_nondouble';D=Path('/tmp/ico9sixpure')
def prepare():
 with gzip.open(O/'input9.json.gz','rt')as f:N=json.load(f)
 keep=set(map(int,(O/'terminalIds.dat').read_text().split()));T={}
 for j,_,n,_,*v in N:
  if j not in keep or j in T:continue
  q=v[0].split();c=list(map(int,q[2:2+n]));assert int(q[2+n])==3;sh=[i for i,a in enumerate(c)if a.bit_count()==3];g=[list(map(int,s.split()))for s in v[1:4]];assert len(sh)in(11,12)
  s={sum(1<<i for i in p)for p in itertools.combinations(sh,11)}; reps=[]
  while s:
   a=min(s);U={a};prev=set()
   while len(prev)!=len(U):
    prev=U.copy()
    for w in prev:
     for p in g:U.add(sum(1<<p[i] for i in sh if w>>i&1))
   assert U<=s;s-=U;reps.append(a)
  T[j]=[]
  for m in reps:
   z=v.copy();z[0]=f'true9_{j}_{m} '+' '.join(v[0].split()[1:]);T[j].append([m,*z])
 with gzip.open(O/'terminal26_allmarks.json.gz','wt')as f:json.dump(T,f,separators=(',',':'))
 print('PASS all native signed complete 11-mark subsets of remaining',len(T),'sources after true identical-copy permutation witnesses',sum(map(len,T.values())),flush=True)
def run(j,st,cap):
 T=json.load(gzip.open(O/'terminal26_allmarks.json.gz','rt'));Q=sorted([(int(a),m,Z)for a,W in T.items()for m,*Z in W],key=lambda t:(len(T[str(t[0])]),t[0],t[1]));Q=[r for t,r in enumerate(Q)if t%st==j]
 hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];dest=O/f'terminal26_{j}.log';done={v.split()[0]for v in dest.read_text().splitlines()if v.split()and v.split()[-1]=='NONE'}if dest.exists()else set()
 with dest.open('a')as f:
  to=[z for a,m,z in Q if z[0].split()[0]not in done]
  for t in range(0,len(to),3):
   B=to[t:t+3];s='\n'.join(hd+[str(len(B))]+[w for r in B for w in r])+'\n';subprocess.run([D/'reverseNative',str(cap),'8'],input=s,text=True,stdout=f,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
if __name__=='__main__':
 if len(sys.argv)==1:prepare()
 else:run(*map(int,sys.argv[1:]))
