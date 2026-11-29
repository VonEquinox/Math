from pathlib import Path
import json,re
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';J=json.loads((p.parent/'k13m32/all.json').read_text());ctl=(p/'zero-triple-positive.log').read_text().splitlines()
assert {tuple(map(int,l.split(' target ')[1].split(' lifts')[0].split()))for l in ctl if l.startswith('PASS physical')}=={(6,2),(8,5),(13,3),(16,4)}
# Additional native matrix evaluation on the first true deck of each independent control.
cor=[]
def gen(s,m):
 if len(s)==6:cor.append(s+(1-m,));return
 for a in range(m+1):gen(s+(1-a,),m-a)
gen((),5)
for j in (3,4,5,6):
 l=next(l for l in ctl if l.startswith('TRUE plant'+str(j)+' '));a=list(map(int,l.split('ids ')[1].split()));q=int(l.split('marked ')[1].split()[0]);_,k,h,*ns=(p/f'plant{j}.jobs').read_text().split();k,h=int(k),int(h);assert len(a)==sum(map(int,ns));v=[sum(sum(cor[r][i]for i in range(7)if z>>i&1)==1 for r in a)for z in range(128)];assert v[q]==v[127^q]==h and v[0]==v[127]==0 and all(t>=k for i,t in enumerate(v)if i not in(0,127,q,127^q)) and all(v[1<<i]==k for i in range(7))
out={}
for src,sch in [('zero-first-free.log','zero-first.jobs'),('zero-wide-free.log','zero-wide.jobs')]:
 if not(p/src).exists():continue
 A={l.split()[0]:tuple(map(int,l.split()[1:]))for l in(p/sch).read_text().splitlines()}
 for l in(p/src).read_text().splitlines():
  u=l.split()
  if not l.startswith('COMPLETE ')or u[2]!='NO' or u[-2:]!=['orientations','0']:continue
  i,d=map(int,u[1].split('-'));_,a,b,c,e,P,T,h,_,sp,_,ss=J[i];kf,hf,af,bf,cf,df,ef,y,z=A[u[1]];assert (kf,hf,af,bf,cf,df,ef)==(13,8,a,b,c,d,e)and not ss and not sp[0]and (int(u[4]),int(u[6]))==(P,T)and u[7]=='frames'and int(u[8])>=2 and a+b+c+d+e+y+z==32;out[u[1]]=l
(n/'h8-zero-triple-first-cert.log').write_text(''.join(out[x]+'\n'for x in sorted(out)));print('PASS four native controls each evaluated directly on all 128 input points; exact true high/pair-first receipts',len(out))
