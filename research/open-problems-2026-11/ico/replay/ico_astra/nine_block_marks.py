"""A short exhaustive strong-marker disjunction for an original source with h short circuits and ≥11 distinct failed native images. At most h-11 shorts are not such failures. Partition ALL 3-slot shorts into h-10 disjoint nonempty blocks (drop 2-slot signed marks). Therefore at least one WHOLE block is truly marked. Requiring multiple marks on a branch is justified globally, not chosen by guess. Only physical source signed-duplicate flips are used to identify duplicate branches. Marker distribution by distinct carriers affects speed, never completeness."""
from nine_eight_physical_front import *
from collections import defaultdict
def files(key):
 if key.startswith('e'):
  k=int(key[1]);return D,D/f'type{k}.dat',json.load(gzip.open(D/f'args{k}.gz','rt'))
 n=int(key[1:]);T=h/'nine_true_top';return T,h/f'nine_allpure/byN/n{n}.dat',json.load((T/f'run{n}.json').open())
def prep(key):
 T,f,B=files(key);rec={int(a[0]):a for l in f.open()if(a:=l.split())};done=set();out={};F={}
 if key.startswith('e')and (D/f'finalpending{key[1]}.json').exists():targets=set(json.load((D/f'finalpending{key[1]}.json').open()))
 else:targets={w[0]for w in B}
 for i,m,n,ng,*v in B:
  if i in done or i not in targets:continue
  done.add(i);q=v[0].split();S=list(map(int,q[2:2+n]));short=[j for j,s in enumerate(S)if s.bit_count()<=3];assert len(short)==int(rec[i][6]);tr=[j for j in short if S[j].bit_count()==3];ns=len(short)-10;assert 1<=ns<=len(tr);pi=int(q[2+n]);gs=[list(map(int,z.split()))for z in v[1:1+pi]];B0=[[]for _ in range(ns)];sg=list(map(int,v[-1].split()));assert all(sg[x]!=0 for x in tr)
  # Alternate through carriers, beginning with the repeated ones; put marked triples from different carriers in every block where possible.
  carrier=defaultdict(list)
  for t in tr:carrier[sg[t]].append(t)
  cur=sorted(carrier.values(),key=lambda x:(-len(x),x))
  while any(cur):
   for lst in cur:
    if lst:
     t=lst.pop(0);b=min(range(ns),key=lambda j:(len(B0[j]),sum(sg[x]==sg[t]for x in B0[j]),j));B0[b].append(t)
  assert sorted(z for v0 in B0 for z in v0)==sorted(tr)and min(map(len,B0))>0
  masks=[sum(1<<t for t in v0)for v0 in B0];minO=[]
  for m0 in masks:
   g={m0};old=set()
   while old!=g:
    old=set(g)
    for a in old:
     for perm in gs:g.add(sum(1<<perm[j]for j in range(n)if a>>j&1))
   minO.append(min(g))
  DQ=[]
  for m0 in sorted(set(minO)):
   new=v.copy();new[0]=f'b{key}_{i}_{m0} '+' '.join(q[1:]);DQ.append([m0,*new])
  out[i]=DQ;F[i]=masks
 with gzip.open(T/f'blockmarks_{key}.gz','wt')as t:json.dump(out,t,separators=(',',':'))
 with gzip.open(T/f'blockproof_{key}.gz','wt')as t:json.dump(F,t,separators=(',',':'))
 print('PASS signed subset disjunction on physical source',key,len(out),'source records;',sum(map(len,out.values())),'actual branches, all true by disjoint partition (deduplicating only actual label swaps)',flush=True)
def run(key,j,n,lim):
 T=D if key.startswith('e')else h/'nine_true_top';f=T/f'blockmarks_{key}.gz';X={int(i):v for i,v in json.load(gzip.open(f,'rt')).items()};H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=T/f'blockmarks_{key}_{j}.log';out={l.split()[0]for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set();jobs=[]
 for i,v in sorted(X.items(),key=lambda item:(len(item[1]),-min(s[0].bit_count()for s in item[1]),item[0])):
  if i%n==j:jobs.extend(y for m,*y in v if y[0].split()[0]not in out)
 with dest.open('a')as f:
  for a in range(0,len(jobs),10):
   z=jobs[a:a+10];subprocess.run(['/tmp/ico9sixpure/robustNative',str(lim),'8'],text=True,input='\n'.join(H+[str(len(z))]+[v for w in z for v in w])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
if __name__=='__main__':
 if len(sys.argv)==2:prep(sys.argv[1])
 else:run(sys.argv[1],*map(int,sys.argv[2:]))
