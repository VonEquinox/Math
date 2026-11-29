"""For physical cone searches enumerate candidate EXACT native failures only to derive a disjunction of sound lower-bound marks. On one-mixed sources, forget the two-slot circuit mark AFTER contraction tests, as that circuit has no distinguished signed carrier. Enlarging allowed configurations here is safe."""
from nine_eight_physical_front import *
from itertools import combinations
def locations(key):
 if key in ('e0','e1','e1m'):
  k=int(key[1]);U=set(json.load((D/f'finalpending{k}.json').open()))
  if key=='e1m':U &= {int(a[1])for l in(D/'origin.dat').open()if(a:=l.split())and a[0]=='1'and a[2]=='mixed'}
  return D,D/f'type{k}.dat',json.load(gzip.open(D/f'args{k}.gz','rt')),U
 n=int(key[1:]);T=h/'nine_true_top';table=h/'nine_allpure/byN'/f'n{n}.dat';B=json.load((T/f'run{n}.json').open());need={}
 for r in B:need.setdefault(r[0],set()).add(r[1])
 for q in T.glob(f'actual{n}_*.log'):
  for l in q.open():
   a=l.split()
   if a and a[-1]=='NONE':_,i,m=a[0].split('_');need[int(i)].discard(int(m))
 R0={i for i,m in need.items()if m}
 if n==39 and (T/'pending39_final.json').exists():R0 &= set(json.load((T/'pending39_final.json').open()))
 return T,table,B,R0
def prep(key):
 T,F,inp,P=locations(key);L=[l for l in F.open()if int(l.split()[0])in P];req={int(l.split()[1])for l in L};r={i:list(map(int,x.split()[2:]))for i,x in enumerate((h/'nine_one_opp/rankcharts.dat').open())if i in req}
 src=inspect.getsource(c.run);a=src.index(" O=h/");b=src.index(";T=list(combinations",a);src=src[:a]+' R=rank'+src[b:];src=src.replace("for l in (O/f'reduced{tag}.dat').open():","for l in records:");src=src.replace('result={};cnt=Counter()','result={};cnt=Counter();extra={}').replace('G=[n//2','good=[];G=[n//2').replace("cnt0[status or 'survive']+=1","cnt0[status or 'survive']+=1\n    if not status:good.append(tuple(SM[j]for j in f if SM[j].bit_count()==3))").replace("  if 'survive'not in cnt0:","  extra[i]=good\n  if 'survive'not in cnt0:");src=src[:src.index(" (O/f'contract{k}.json').write_text")]+' return extra\n';env=c.__dict__|dict(rank=r,records=L);exec(src,env);S=env['run'](8);assert set(S)==P
 ret={};hist=Counter()
 for i,_,n,_,*v in inp:
  if i not in P or i in ret:continue
  q=v[0].split();cc=list(map(int,q[2:2+n]));g0=int(q[2+n]);sw=[list(map(int,p.split()))for p in v[1:1+g0]];f0={sum(1<<cc.index(u)for u in f)for f in S[i]};mn={b for b in f0 if not any(x!=b and x&b==x for x in f0)};assert all(any(x&b==x for x in mn)for b in f0);A=mn.copy();used=[]
  while A:
   b=min(A);orb={b};seen=set()
   while seen!=orb:
    seen=orb.copy()
    for u in seen:
     for perm in sw:orb.add(sum(1<<perm[k]for k in range(n)if u>>k&1))
   assert orb<=A;A-=orb;used.append(b)
  ret[i]=[]
  for b in used:
   assert b;new=v.copy();new[0]=f'{key}_{i}_{b} '+' '.join(q[1:]);ret[i].append([b,*new])
  hist[len(used)]+=1
 with gzip.open(T/f'exact_marks_{key}.gz','wt')as f:json.dump(ret,f,separators=(',',':'))
 print('PASS actual marks after signed physical contractions',key,len(ret),'all options',sum(len(v)for v in ret.values()),'counts',dict(hist),flush=True)
def run(key,j,n,lim):
 T=D if key.startswith('e')else h/'nine_true_top';X=json.load(gzip.open(T/f'exact_marks_{key}.gz','rt'));P=sorted((int(i),a)for i,a in X.items());H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];dest=T/f'exactmarks_{key}_{j}.log';hits={v.split()[0]for v in dest.read_text().splitlines()if v.split()and v.split()[-1]=='NONE'}if dest.exists()else set()
 with dest.open('a')as f:
  for i,opts in sorted(P,key=lambda t:(len(t[1]),t[0])):
   if i%n!=j:continue
   batch=[vs for m,*vs in opts if vs[0].split()[0]not in hits]
   if batch:subprocess.run(['/tmp/ico9sixpure/robustNative',str(lim),'8'],input='\n'.join(H+[str(len(batch))]+[w for vs in batch for w in vs])+'\n',text=True,stdout=f,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
if __name__=='__main__':
 if len(sys.argv)==2:prep(sys.argv[1])
 else:run(sys.argv[1],*map(int,sys.argv[2:]))
