from pathlib import Path
from itertools import combinations
import subprocess,sys
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));name=sys.argv[2];job=(p/(name+'.jobs')).read_text().strip();s=(p/(name+'.fullstate')).read_text().splitlines()[0].split()[5:];w=[0]*35
for z in s:
 a,b=map(int,z.split(':'));w[T.index((a//100,a//10%10,a%10))]=b
def gen(y,n):
 if len(y)==6:yield y+(1-n,);return
 for i in range(n+1):yield from gen(y+(1-i,),n-i)
RR=list(gen((),5));v=subprocess.check_output([sys.argv[1]],input=job+' '+' '.join(map(str,w))+'\n',text=True);L=v.splitlines();assert L[-1].split()[2]=='YES'
q0=int(next(z for z in L if z.startswith('TRUE ')).split(' marked ')[1].split()[0]);H=[RR[int(i)]for i in next(z for z in L if z.startswith('TRUE ')).split('ids ')[1].split()];k,h=map(int,job.split()[1:3]);G=[sum(sum(r[i] for i in range(7) if s>>i&1)==1 for r in H)for s in range(128)]
assert all(d==0 if s in(0,127)else d==h if s in(q0,127^q0)else d==k if min(s.bit_count(),(s^127).bit_count())==1 else d>=k for s,d in enumerate(G))
exp=int(L[-1].split(' P ')[1].split()[0]);assert sum(G[(1<<i)|(1<<j)]-k for i,j in combinations(range(7),2))+k-h==exp
print('PASS blind native physical panel',name,'k',k,'h',h,'total',len(H),'P',exp,'all 128 sets');print(L[-1])

