from pathlib import Path
from itertools import product
p=Path(__file__).resolve().parent;o=p/'h5boundary';H=5
for B in range(3,8):
 z=p/'zero_single_actual'/f'first-h5-b{B}';l=Path(str(z)+'.log').read_text().splitlines()[-1];w=Path(str(z)+'-low.log').read_text().splitlines()[-1].split();assert l.startswith(f'B {B} C {15-2*B} ')and l.endswith('surviving upper systems '+w[1])and w[0]=='TOTAL'and w[-4:]==['0']*4
m=0;n=0;jobs=[]
for B in range(3):
 for a,b,c,e in product(range(6),range(3),range(5),range(7)):
  if 6*a+2*b+7*c+4*e!=22-B or 4*a+3*b+3*c+2*e>23:continue
  k=f'b{B}-a{a}'+(f'w{b}'if b else'')+f'c{c}e{e}';q=o/(k+'.in');w=o/(k+'-complete.log');h,nf,ee,bB,C,lab,reps=map(int,q.open().readline().split());assert (h,nf,ee,bB,C)==(5,a+b+c,e,B,15-2*B);z=w.read_text().splitlines();assert len(z)==reps+1 and z[-1].endswith('native systems zero')and z[-1].startswith(f'COMPLETE h 5 high32 {nf} high221 {e} selected high range 0 {reps} ');v=z[-1].split();m+=int(v[v.index('targets')+1]);n+=int(v[v.index('fourth')+1]);jobs.append(k)
print('h5 B>=3 discarded native branches 3..7. B<=2, type41=0,1,2: all',len(jobs),'high shape types,',m,'integral degree+parity marked targets;',n,'fourth+capacity candidates all rejected by unrestricted low-column reconstruction. Thus B<=2, at least three original 41 sheets.')
