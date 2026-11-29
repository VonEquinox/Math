"""Literal-exhaustive protected native failure sets and positive cell quorum. File writes are append-only; a missing job, unsuccessful sparse template, or weak numerical bound is OPEN. All lifted source heights arise from the punctured cone; no symmetry of the lift is assumed."""
from pent10_gamma_puncture import *
from itertools import combinations
import gzip
from math import gcd
from functools import reduce
R=O/'mass';R.mkdir(exist_ok=True)
def canon(d):return min(tuple(sorted(g[j]for j in d))for g in stabilizer)
def marked(n):
 name=R/f'n{n}.dat'
 if name.exists():return [tuple(map(int,l.split()))for l in name.open()]
 idx={}
 for a in combinations(sorted(ground),n):
  if a in idx:continue
  for g0 in stabilizer:idx[tuple(sorted(g0[j] for j in a))]=a
 D=sorted(set(idx.values()));assert len(idx)==__import__('math').comb(25,n);name.write_text(''.join(' '.join(map(str,v))+'\n'for v in D));return D
def prepare():
 files=[f for p in(O/'gamma_cover',O/'gamma_pentsup',O/'gamma_pentline') for f in p.glob('*.json')];all0={};eidx={u:i for i,u in enumerate(E)}
 for f in files:
  d=tuple(map(int,f.stem.split('_')));o=json.loads(f.read_text());q=F(o['q'])
  if q<=10:continue
  w=[(E[i],round(F(x)*10**5))for i,x in o['weights']if round(F(x)*10**5)];gg=reduce(gcd,[x for a,x in w]);w=[(a,x//gg)for a,x in w]
  for g0 in G:
   if g0[0]!=0:continue
   z=tuple(sorted((eidx[(g0[i],g0[32+j])],x)for(i,j),x in w));all0[z]=1
 templ=sorted(all0,key=lambda x:(len(x),x));p=R/'templates.dat'
 with p.open('w')as f:
  print(len(templ),file=f)
  for w in templ:print(len(w),*(v for ii,x in w for v in(*E[ii],x)),file=f)
 with gzip.open(R/'templates.json.gz','wt')as f:json.dump(templ,f,separators=(',',':'))
 print('PASS fixed positive integer template dictionary, exact lift symmetry-free target stabilizer images',len(templ),'stored rays',len(files),flush=True)
 for n in(6,7):print('covered by n-genuine stratum',n,'full distinct H3_F orbit census',len(marked(n)),flush=True)
def init_excluded(n,D):
 already=set();files=[f for p in(O/'gamma_cover',O/'gamma_pentsup',O/'gamma_pentline') for f in p.glob('*.json')]
 raw={}
 for f in files:
  try:q=F(json.loads(f.read_text())['q'])
  except Exception:continue
  if q<=10:continue
  d=tuple(map(int,f.stem.split('_')))
  if len(d)<n:continue
  for t in combinations(d,n):
   if t not in raw:raw[t]=canon(t)
   already.add(raw[t])
 return already
def run(n,k,s,restart=False):
 D=marked(n);Z=init_excluded(n,D);fp=R/f'result_n{n}_{k}of{s}.log';Y0=gzip.open(R/'templates.json.gz','rt');W=json.load(Y0);Y0.close();done=set()
 if fp.exists():
  for l in fp.open():
   t=l.split()
   if t and t[0]in('COVER','OPEN'):done.add(int(t[1]))
 c=subprocess.Popen(['/tmp/ico_punc9/massT',R/'templates.dat'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 with fp.open('a')as f:
  for i in range(k,len(D),s):
   if i in done or D[i]in Z:continue
   Y,nr=catalog(D[i]);c.stdin.write(str(len(Y))+' '+' '.join(str(z)for u in Y for z in u)+'\n');c.stdin.flush();j=int(c.stdout.readline())
   if j<0:print('OPEN',i,len(Y),flush=True,file=f);continue
   # Independent exact maximum on every allowed rectangle for this explicit certificate.
   w=W[j];on=sum(x for p,x in w);mx=max(sum(x for ix,x in w if (r>>E[ix][0]&1)and(z>>E[ix][1]&1))for r,z in Y);assert on>10*mx
   print('COVER',i,j,on,mx,nr,len(Y),flush=True,file=f)
 c.stdin.close();assert c.wait()==0
 print('PASS one complete native-orbit mass quota shard with explicit OPEN cases',n,k,s,flush=True)
def tally(n):
 D=marked(n);Q=init_excluded(n,D);indx={d:i for i,d in enumerate(D)};x={indx[t]for t in Q};o=set();logs=0
 for p in R.glob(f'result_n{n}_*of*.log'):
  for l in p.open():
   t=l.split()
   if t[0]=='COVER':x.add(int(t[1]));assert int(t[3])>10*int(t[4]);logs+=1
   elif t[0]=='OPEN':o.add(int(t[1]))
 print('exact current protected deficiency coverage size',n,'native stabilizer strata',len(D),'certified',len(x),'remaining',len(D)-len(x),'including no matching template',len(o-x),'explicit sparse exact local certificates',logs,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--prepare':prepare()
 elif sys.argv[1]=='--tally':tally(int(sys.argv[2]))
 else:run(*map(int,sys.argv[1:]))
