"""Original unrestricted 6D/11-source, nine directions: for every high-N both-pure diagram with EXACTLY 11 short vertices, all must genuinely break native balance. Apply genuine-source contraction and full native colored-flag/stress search. The one-mixed atlas stops at N=36, and all other nine-axis decoration types were previously ruled out. Heights and target geometry are original, not pentagon-puncture."""
from nine_seven_physical import mk
from pathlib import Path
from collections import Counter
import sys,inspect,subprocess,json,gzip,os
import nine_seven_source_contractions as c
h=Path(__file__).resolve().parent;D=h/'nine_true_top';D.mkdir(exist_ok=True)
def prep(n):
 rec=(h/f'nine_allpure/byN/n{n}.dat').read_text().splitlines();rows=[q.split()for q in rec];assert all(int(q[5])==n and 11<=int(q[6])<=15 for q in rows);need={int(q[1])for q in rows};r={i:list(map(int,s.split()[2:]))for i,s in enumerate((h/'nine_one_opp/rankcharts.dat').open())if i in need};assert need==set(r)and all(len(v)==84 for v in r.values())
 src=inspect.getsource(c.run);a=src.index(" O=h/");b=src.index(";T=list(combinations",a);src=src[:a]+' R=rank'+src[b:];src=src.replace("for l in (O/f'reduced{tag}.dat').open():","for l in records:");src=src[:src.index(" (O/f'contract{k}.json').write_text")]+' return result\n';loc=dict(c.__dict__,rank=r,records=rec);exec(src,loc,loc);closed=loc['run'](0);U={};B=[];F=[]
 for l in rec:
  i=int(l.split()[0])
  if i in closed:U[i]='contraction';continue
  i,s,w=mk(l,r,n);U[i]=s
  if s:continue
  assert all(u[3]==2 for u in w);assert int(l.split()[6])!=11 or(len(w)==1 and w[0][1].bit_count()==11);B+=w
 (D/f'status{n}.json').write_text(json.dumps(U,sort_keys=True));(D/f'run{n}.json').write_text(json.dumps(B,separators=(',',':')));print('PASS original P width11,',n,'total circuits, signed exact native role/contraction groups',dict(Counter(U.values())),'target programs',len(B),flush=True)
def run(n,j,k,cap):
 B=json.loads((D/f'run{n}.json').read_text());hd=Path('/tmp/ico_gall30.dat').read_text().splitlines();hd=hd[:3+int(hd[2])];dest=D/f'actual{n}_{j}.log';done={l.split()[0]for l in dest.read_text().splitlines()if l.split()and l.split()[-1]=='NONE'}if dest.exists()else set()
 with dest.open('a')as f:
  for a,w in enumerate(B):
   if a%k!=j or w[4].split()[0]in done:continue
   v=subprocess.run(['/tmp/ico9sixpure/reverseNative',str(cap),'8'],env=dict(os.environ,ICO_MINFAILED='11'),text=True,input='\n'.join(hd+['1',*w[4:]])+'\n',stdout=f,check=True)
if __name__=='__main__':
 if len(sys.argv)==2:prep(int(sys.argv[1]))
 else:run(*map(int,sys.argv[1:]))
