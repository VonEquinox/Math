"""Original 6D, nine axes: one true opposite source pair, one same-oriented double. In the highest mixed coefficient level N=36 all 573 diagrams have exactly eleven short supports; ten are true triangle failures and the remaining opposite two-slot has a genuinely nonzero defect in a 2D covector plane, not a forced line normal. Use weak mandatory TRIANGLE model only; the two-slot is not assigned any fake plane normal."""
from nine_seven_physical import mk
from pathlib import Path
from collections import Counter
import json,gzip,subprocess,os,sys
p=Path(__file__).resolve().parent;R=p/'nine_one_opp';T=p/'mixed36';T.mkdir(exist_ok=True)
def prep():
 L=[l for l in(R/'reduced.dat').open()if l.split()[5]=='36'];assert len(L)==573 and all(s.split()[6]=='11'for s in L);raw={int(s.split()[1])for s in L};R0={j:list(map(int,l.split()[2:]))for j,l in enumerate((R/'rankcharts.dat').open())if j in raw};X=[];hist=Counter();known=set()
 for f in R.glob('star_*.log'):
  pass
 for l in L:
  i,reason,z=mk(l,R0,'mx36');assert not reason and len(z)==1;w=z[0];q=w[4].split();c=list(map(int,q[2:2+36]));assert sum(t.bit_count()==2 for t in c)==1 and w[1].bit_count()==10 and all(c[j].bit_count()==3 for j in range(36)if w[1]>>j&1);X.append(w);q=l.split();hist[sum(v==0 for v in R0[int(q[1])])]+=1
 with gzip.open(T/'rows.gz','wt')as f:json.dump(X,f,separators=(',',':'))
 print('PASS all 573 entire global original N36 mixed charts: exact 10 required triangle marks each, one additional TRUE rank-1 quotient positive pair allowed free',dict(hist),flush=True)
def run(sh,nd,cap):
 X=json.load(gzip.open(T/'rows.gz','rt'));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];G=T/f'actual_{sh}.log';done={v[0]for l in G.open()if(v:=l.split())and v[-1]=='NONE'}if G.exists()else set()
 q=[]
 for i,m,n,d,*v in X:
  if i%nd!=sh or v[0].split()[0]in done:continue
  q.append(v)
 with G.open('a')as f:
  for k in range(0,len(q),6):
   Y=q[k:k+6];subprocess.run(['/tmp/ico9sixpure/robustNative',str(cap),'8'],input='\n'.join(H+[str(len(Y))]+[s for v in Y for s in v])+'\n',text=True,env=dict(os.environ,ICO_MINFAILED='11'),stdout=f,stderr=subprocess.DEVNULL,check=True)
if __name__=='__main__':prep()if len(sys.argv)==1 else run(*map(int,sys.argv[1:]))
