from pathlib import Path
from itertools import combinations
import subprocess,sys
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));arr=[]
def gen(a,n):
 if len(a)==6:arr.append(a+(1-n,));return
 for i in range(n+1):gen(a+(1-i,),n-i)
gen((),5)
for j in (5,4):
 r=(p/f'plant{j}.fullstate').read_text().splitlines()[0].split()[5:];t=[0]*35
 for z in r:
  a,w=map(int,z.split(':'));t[T.index((a//100,a//10%10,a%10))]=w
 job=(p/f'plant{j}.jobs').read_text().strip();raw=subprocess.check_output([sys.argv[1]],input=job+' '+' '.join(map(str,t))+'\n',text=True);(p/f'cojointprice-positive{j}.log').write_text(raw);L=raw.splitlines();assert L[0]=='READY OWNERSTREAM'and L[-1].split()[2]=='YES';a=next(z for z in L if z.startswith('TRUE '));q=int(a.split(' marked ')[1].split()[0]);rows=[arr[int(v)]for v in a.split('ids ')[1].split()];k,h=map(int,job.split()[1:3])
 for s in range(128):
  v=sum(sum(x for i,x in enumerate(b)if s>>i&1)==1 for b in rows);assert v==(0 if s in (0,127)else h if s in(q,127^q)else k) if s in(0,127,q,127^q)or min(s.bit_count(),(127^s).bit_count())==1 else v>=k
 print('PASS cojointprice recovered real witness',j,'k',k,'h',h,'rows',len(rows),'on all 128 native points; no E/Y/D supplied',flush=True)
