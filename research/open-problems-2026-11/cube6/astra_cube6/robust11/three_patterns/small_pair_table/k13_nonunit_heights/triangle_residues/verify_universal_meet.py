from pathlib import Path
from itertools import product
p=Path(__file__).resolve().parent;rr=[]
def rows(a,n):
 if len(a)==6:rr.append(a+(1-n,));return
 for i in range(n+1):rows(a+(1-i,),n-i)
rows((),5)
for n,k,h,b in ((4,6,2,0),(5,8,5,1)):
 q=(p/f'universalmeet-positive{k}.log').read_text().splitlines();t=q[-1].split();assert t[2]=='YES'and int(t[t.index('native-D-join')+1].split('/')[0])>0;line=next(l for l in q if l.startswith('TRUE'));A=[rr[int(i)]for i in line.split('ids ')[1].split()];mask=int(line.split('marked ')[1].split()[0]);assert sum(-3 in a and 0 in a for a in A)==b
 for s in range(128):
  v=sum(sum(z for i,z in enumerate(a)if s>>i&1)==1 for a in A);assert (v==0 if s in(0,127)else v==h if s in(mask,127^mask)else v==k if min(s.bit_count(),(127^s).bit_count())==1 else v>=k)
 print('PASS universalmeet recovered real witness',len(A),'rows',k,h,'true 41:',b,'all 128 inputs')
