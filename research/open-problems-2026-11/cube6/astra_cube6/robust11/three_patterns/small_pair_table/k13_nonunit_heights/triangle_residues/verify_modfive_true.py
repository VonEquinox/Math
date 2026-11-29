from pathlib import Path
from itertools import combinations
from collections import Counter
import subprocess,sys
p=Path(__file__).resolve().parent;I=range(7);E=list(combinations(I,2));T=list(combinations(I,3));A=[tuple(map(int,l.split()))for l in(p/'plant5.native').read_text().splitlines()];defhit=lambda H,t:sum(sum(r[i]for i in t)==1 for r in H);q=next(e for e in E if defhit(A,e)==5);vs=[i for i in I if i not in q];H=A+[tuple(int(i in e)for i in I)for e in [q,q]+[(vs[j],vs[(j+1)%5])for j in range(5)]];assert len(H)==27;types=[(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1),(1,)*5];typ=lambda r:types.index(tuple(sorted([1-x for x in r if x!=1],reverse=True)));Z=Counter(typ(r)for r in H);mask=sum(1<<i for i in q)
for s in range(128):
 t=[i for i in I if s>>i&1];val=defhit(H,t);assert val==0 if s in(0,127) else val==5 if s in(mask,127^mask)else val==10 if min(len(t),7-len(t))==1 else val>=10
D=Counter(tuple(i for i in I if r[i]<=0)for r in H if typ(r)==3);F=Counter(tuple(i for i in I if r[i]<=0)for r in H if typ(r)==4);Y=Counter(tuple(i for i in I if r[i]==0)for r in H if typ(r)==5);cost=Counter({t:defhit(H,t)-10+D[t]-2*F[t]+3*Y[t]for t in T});W=[defhit(H,t)-10+D[t]+F[t]for t in T];job='modfive10 10 5 '+' '.join(str(Z[i])for i in range(7));(p/'plant-modfive.jobs').write_text(job+'\n');(p/'plant-modfive.signed').write_text('potential '+' '.join(str(cost[t])for t in T)+'\nSUMMARY 10 '+str(sum(cost.values()))+' '+str(Z[4])+' integralB 1\n');(p/'plant-modfive.native').write_text(''.join(' '.join(map(str,r))+'\n'for r in H));rows=[]
def gen(a,n):
 if len(a)==6:rows.append(a+(1-n,));return
 for j in range(n+1):gen(a+(1-j,),n-j)
gen((),5)
for exe in sys.argv[1:]:
 if 'raw' in exe:out=subprocess.check_output([exe],input=job+' '+' '.join(map(str,W))+'\n',text=True)
 else:out=subprocess.check_output([exe,p/'plant-modfive.jobs',p/'plant-modfive.signed','-1','1'],text=True)
 assert ' YES 'in out;allowed=0
 for l in out.splitlines():
  if not l.startswith('TRUE'):continue
  M=int(l.split(' marked ')[1].split()[0]);V=[rows[int(i)]for i in l.split('ids ')[1].split()];assert len(V)==27;allowed+=1
  for s in range(128):
   t=[i for i in I if s>>i&1];g=defhit(V,t);assert g==0 if s in(0,127)else g==5 if s in(M,127^M)else g==10 if min(len(t),7-len(t))==1 else g>=10
 assert allowed
 if 'signed' in exe:assert ' Mod5-looks 'in out and int(out.split(' Mod5-pair ')[1].split()[0])>=1
 print('PASS true k=10, h=5, two D and four Y, blind unpinned actual hole global pair checks',exe,allowed,out.splitlines()[-1],flush=True)
