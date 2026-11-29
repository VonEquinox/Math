"""Schedule exact-status rows that remain after pooling solved monotone and exact certificates. K6 mode uses the full true-vector common scale cut equations (clustered by carrier), rather than merely checking signed scalar supports one source at a time. No cutoffs are promoted."""
from nine38_joint_status_ledger import *
import subprocess,os,sys
H0=Path('/tmp/ico_gall30.dat')
def prep():
 R,done=collect(verbose=True);P0=set(json.load((T/'pending38_final.json').open()));F={i:v for i,v in R.items()if i in P0 and v};print('native jobs:',len(F),'still retained exact true statuses',sum(map(len,F.values())),dict(sorted(Counter(map(len,F.values())).items())),flush=True);(T/'fused_status38.json').write_text(json.dumps(F,separators=(',',':')))
def go(j,nd,cap,k6):
 X=json.load((T/'run38.json').open());R={int(i):set(z)for i,z in json.load((T/'fused_status38.json').open()).items()};seen=set();Z=[];H=H0.read_text().splitlines();H=H[:3+int(H[2])];nm='fusedK638'if k6 else'fused38';dst=T/f'{nm}_{j}.log';info=T/f'k6eqproof38_{j}.trace';ex='/tmp/ico9sixpure/'+('k6AmplitudeNative9'if k6 else'fixedStatusNative9')
 for i,m,n,ng,*v in X:
  if i not in R or i in seen:continue
  seen.add(i);s0=v[0].split(' ',1)[1]
  for b in R[i]:Z.append((len(R[i]),i,b,[f'xs38_{i}_{b} '+s0,*v[1:]]))
 Z.sort();Z=Z[j::nd]
 with dst.open('a')as f,info.open('a')as g:
  for a in range(0,len(Z),8):
   bb=Z[a:a+8];subprocess.run([ex,str(cap),'8'],text=True,input='\n'.join(H+[str(len(bb))]+[y for _,_,_,v in bb for y in v])+'\n',env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=g if k6 else subprocess.DEVNULL,check=True)
if __name__=='__main__':prep()if len(sys.argv)==1 else go(*map(int,sys.argv[1:]))
