from ten_nine_real_native import *
from collections import defaultdict
def ready():
 X=json.load(gzip.open(P/'native.gz','rt'));M={}
 for i,h,n,T,w,g in X:
  if h!=12:continue
  C=list(map(int,T[0].split()[1:1+n]));A=[k for k in range(h)if C[k]&1];B=[k for k in range(h)if C[k]&2];D=[k for k in range(h)if not(C[k]&3)]
  if len(A)!=4:continue
  assert len(B)==len(D)==4;assert all(C[k].bit_count()==3 for k in A+B+D)
  F=(1<<h)-1;shared=sum(1<<k for k in A+D);M[i]=([shared],[F^(1<<k)for k in B],[F]+[F^(1<<k)for k in B])
 return M
def count():
 R=ready();counts={i:[set(w),set(x),set(y)]for i,(w,x,y)in R.items()}
 for f in P.glob('heavy_*.log'):
  for l in f.open():
   a=l.split()
   if a and a[-1]=='NONE':
    mode,i,t=map(int,a[0][3:].split('_'));assert i in R and t in R[i][mode];counts[i][mode].discard(t)
 return {i for i,ls in counts.items()if not all(ls)}
def run(mode,j,nsh,cap):
 Q=summary();X=json.load(gzip.open(P/'native.gz','rt'));T0={i:x for i,h,n,x,w,g in X};R=ready();H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];f=(P/f'heavy_{mode}_{j}.log').open('a');tasks=[]
 for idx,(i,choices)in enumerate(sorted(R.items())):
  if i not in Q or i%nsh!=j:continue
  T=T0[i]
  for b in choices[mode]:tasks.append([f'h9p{mode}_{i}_{b}'+T[0],*T[1:]])
 for k in range(0,len(tasks),3):
  v=tasks[k:k+3];subprocess.run(['/tmp/ico9sixpure/'+('signVirtualNative10'if mode==2 else'robustNative10'),str(cap),'8'],input='\n'.join(H+[str(len(v))]+[z for y in v for z in y])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,text=True,check=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
