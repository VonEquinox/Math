from pathlib import Path
from itertools import combinations

def gen(n):
 x=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(x[2]);W=[]
 for row in Path(f'/tmp/ico_graph6_{n}.list').read_text().splitlines():
  name,N,*cs=row.split();C=list(map(int,cs));assert len(C)==int(N);I={q:i for i,q in enumerate(C)};G=[]
  for a,b in combinations(range(11),2):
   D=[q^(1<<a|1<<b)if(q>>a^q>>b)&1 else q for q in C]
   if set(D)==set(C):G.append([I[q]for q in D]);
  W.append([row+f' {len(G)}']+[' '.join(map(str,g))for g in G])
 Path(f'/tmp/ico_graph6_{n}.dat').write_text('\n'.join(x[:h]+[str(len(W))]+[v for g in W for v in g])+'\n');print(n,len(W))
if __name__=='__main__':
 for n in(30,32):gen(n)
 c=Path('/tmp/ico_control6d0.dat').read_text().splitlines();q=c[-1].split();N=int(q[1]);pp=[0,1,2,4,5,6,7,8,9,10,3];cs=[sum(1<<pp[i]for i in range(11)if int(z)>>i&1)for z in q[2:2+N]];c[-1]='graph0_300001600010 '+str(N)+' '+' '.join(map(str,cs))+' 0';Path('/tmp/ico_graph6_ctrl.dat').write_text('\n'.join(c)+'\n')
