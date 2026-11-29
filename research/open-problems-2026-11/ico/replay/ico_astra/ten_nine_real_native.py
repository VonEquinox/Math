"""Physical native tests for the nine-simple-line ten-axis charts. The first run uses a weak but complete disjoint-block disjunction: if h-11 nongenuine shorts are possible, dividing the h shorts in h-10 disjoint blocks ensures that an entire block is genuine. The actual-status run instead includes ALL subsets of >=11 genuine targets for the strengthened scalar contraction kernel; do not use weak disjunction with the latter."""
from pathlib import Path
from itertools import combinations
from collections import Counter,defaultdict
import subprocess,os,sys,gzip,json
P=Path(__file__).resolve().parent/'ten_nine'
def get():
 R={}
 for l in(P/'allSource.dat').open():
  q=list(map(int,l.split()));i,h,n,nh=q[:4];v=q[4:];assert len(v)==3*nh;R[i]=[(v[j],v[j+1],v[j+2])for j in range(0,len(v),3)];assert sum(a!=-1 for m,a,b in R[i])==n
 return R
def job(z):
 V=[0,0,1,2,3,4,5,6,7,8,9];S=sorted((m for m,a,b in z if a>=0),key=lambda m:(m.bit_count(),-m));h=sum(m.bit_count()==3 for m in S);n=len(S);F=(1<<h)-1;assert 11<=h<=13
 A={m:(a,b)for m,a,b in z if a>=0};Z={sum(1<<V[k]for k in range(11)if m>>k&1)for m,a,b in z if m.bit_count()==3};assert len(Z)==9
 R=[min(m.bit_count(),2+(m not in Z))for m in range(1024)];assert all(not all(m^(1<<k)in Z for k in range(10)if m>>k&1)for m in range(1024)if m.bit_count()==4)
 perm=[S.index(m^3 if bool(m&1)!=bool(m&2)else m)for m in S];sw=lambda g:sum(1<<perm[t]for t in range(h)if g>>t&1)
 template=[f' {n} '+ ' '.join(map(str,S))+' 1',' '.join(map(str,perm)),'1 0 1',' '.join(map(str,V+R)),' '.join(str(A[m][0])for m in S)]
 # distribute by carrier, smooth sizes; full block all forced when h=11. No optional sources treated as mandatory outside the selected block.
 forms=defaultdict(list)
 for t,m in enumerate(S[:h]):forms[2047^(A[m][0]|A[m][1])].append(t)
 B=[[]for k in range(h-10)];vals=sorted(forms.values(),key=lambda l:(-len(l),l));cur=0
 while any(vals):
  for L in vals:
   if L:B[cur%len(B)].append(L.pop(0));cur+=1
 weak=sorted({min(f,sw(f))for l in B if(f:=sum(1<<t for t in l))});act=sorted({min(f,sw(f))for k in range(h-10)for M in combinations(range(h),k)if(f:=F^sum(1<<j for j in M))})
 return h,n,template,weak,act
def prepare():
 X=get();DE=Counter();A=[]
 for i,z in X.items():
  h,n,t,w,g=job(z);DE[h,n]+=1;A.append([i,h,n,t,w,g])
 with gzip.open(P/'native.gz','wt')as f:json.dump(A,f,separators=(',',':'))
 print('PASS native actual requirements',len(A),'h,N distribution',dict(sorted(DE.items())),'weak cases',sum(len(z[4])for z in A),'true status alternatives',sum(len(z[5])for z in A),flush=True)
def summary():
 X=json.load(gzip.open(P/'native.gz','rt'));D=[{}for _ in range(2)];ids={v[0]:v for v in X}
 for i,h,n,t,w,g in X:D[0][i]=set(w);D[1][i]=set(g)
 CC=Counter()
 for f in P.glob('native_ph_*.log'):
  for l in f.open():
   a=l.split()
   if not a or a[-1]!='NONE':continue
   k,i,m=map(int,a[0][3:].split('_'));assert i in ids and m in ids[i][4+k];D[k][i].discard(m)
 from ten_nine_star_driver import complete
 from ten_nine_heavy_physical import count as heavy
 trans=P/'star_transfer.json';rem={i for i in ids if D[0][i]and D[1][i]}-complete()-heavy()-({int(k)for k in json.load(trans.open())}if trans.exists()else set());print('physical source classes complete',len(ids)-len(rem),'REMAIN',len(rem),'by short/N',dict(sorted(Counter((ids[i][1],ids[i][2])for i in rem).items())),flush=True);(P/'surv_native.json').write_text(json.dumps(sorted(rem)));return rem
def run(mode,j,nsh,cap):
 X=json.load(gzip.open(P/'native.gz','rt'));virt=os.environ.get('NATIVE_VIRTUAL');ifile=P/f'native_ph_{mode}_{j}{"v" if virt else ""}.log';sol={q.split()[0]for q in ifile.read_text().splitlines()if q.split()and q.split()[-1]=='NONE'}if ifile.exists()else set();P0=set(json.load((P/'surv_native.json').open()))if(P/'surv_native.json').exists()else{x[0]for x in X};zs=[]
 for i,h,n,T,w,a in X:
  if i%nsh!=j or i not in P0:continue
  for m in (a if mode else w):
   name=f't9p{mode}_{i}_{m}';
   if name not in sol:zs.append((h,n,i,m,[name+T[0],*T[1:]]))
 H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];zs.sort(key=lambda z:(z[0],z[1],z[2],z[3]))
 with ifile.open('a')as f:
  for k in range(0,len(zs),10):
   Z=[s[-1]for s in zs[k:k+10]];subprocess.run(['/tmp/ico9sixpure/'+(('signVirtualNative10'if virt else'fixedStatusNative10')if mode else'robustNative10'),str(cap),'8'],input='\n'.join(H+[str(len(Z))]+[v for w in Z for v in w])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prepare()
 elif sys.argv[1]=='sum':summary()
 else:run(*map(int,sys.argv[1:]))
