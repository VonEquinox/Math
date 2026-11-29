"""Cross-height construction only: reuse the physical combined third-order price W of three different genuine decks, NOT their normals. Unknown owners/true orientations/high rows and cut graph are free. The resulting NO never enters an outer ledger."""
from pathlib import Path
import sys,ast,json,math,subprocess
from itertools import combinations
p=Path(__file__).resolve().parent;K=p.parent;N=K/'native_layers';J=json.loads((K/'k13m32/all.json').read_text());cs=[]
def gen(s,r):
 if len(s)==6:cs.append(s+(1-r,));return
 for j in range(r+1):gen(s+(1-j,),r-j)
gen((),5);T3=list(combinations(range(7),3));seeds=[];hs=p.parents[1]/'height_spectrum'
for h,k,rows in [(5,13,[tuple(map(int,l.split()[1:]))for l in(hs/'h5.txt').read_text().splitlines()[1:]]),(3,13,[tuple(map(int,l.split()[1:]))for l in(hs/'h3.txt').read_text().splitlines()[1:]]),(16,16,[cs[int(i)]for i in next(l for l in(N/'native-pairs-positive16.log').read_text().splitlines()if l.startswith('TRUE')).split('ids ')[1].split()])]:
 w=[sum(sum(c[i]for i in u)==1 for c in rows)-k+sum(sorted([1-v for v in c if v!=1],reverse=True)in([3,1,1],[2,2,1])and all(c[i]<=0 for i in u)for c in rows)for u in T3];assert min(w)>=0;dest=p/f'frame-from-{h}.res';dest.write_text(f'leaf {sum(w)} orbit 1 signal '+' '.join(f'{100*a+10*b+c}:{v}'for (a,b,c),v in zip(T3,w)if v)+f'\nSUMMARY 7 k 1 cap {sum(w)} constructive exact fixed w only\n');seeds.append((h,tuple(w),dest))
A=[]
for i,(_,a,b,c,e,P,T,h,g,R,L,s)in enumerate(J):
 if h not in(6,7) or R[0]or s:continue
 for d in range(33):
  z0=32-a-b-c-e-d;y=91-6*a-5*(b+c)-4*(e+d)-2*z0;z=z0-y
  if min(y,z)<0 or y>8 or 5*b+8*d+4*e+9*y+10*z!=260+h+P or 10*c+4*d+12*e+12*y+20*z!=455+T:continue
  for src,w,s0 in seeds:
   if sum(w)!=T+d+e:continue
   sc=math.comb(max(0,y-5)+34,max(0,y-5))*(3**e)*(1+d)*(1+c)**1.4
   A.append((sc+(h-6)*5,src,s0,(f'p{src}v{i}d{d}',13,h,a,b,c,d,e,y,z)))
A.sort(key=lambda x:(x[0],x[1],x[3]));secs=float(sys.argv[2])if len(sys.argv)>2 else 8;good=0;print('physical high and lower rows unknown across',len(A),'distinct actual W-shape probes',flush=True)
for j,(sc,src,st,row) in enumerate(A):
 fn=p/'cross-current.jobs';fn.write_text(' '.join(map(str,row))+'\n')
 try:run=subprocess.run([sys.argv[1],fn,N/'ternary_parity.txt',st],capture_output=True,text=True,timeout=secs)
 except subprocess.TimeoutExpired:continue
 assert run.returncode==0,run.stderr;good+=1;print(run.stdout.strip(),flush=True)
 if 'TRUE 'in run.stdout:break
print('terminal probed rows',good,flush=True)
