"""Direct CSP file for all retained planar signed types, including zero, opposite, and repeated rays."""
from gale_general_data import *
def mk(n,maxD,out):
 data=Path(f'/tmp/ico_galegeneral{n}.dat').read_text().splitlines();nq=int(data[2]);pr=data[:3+nq];K=[]
 for line in Path(f'/tmp/ico_degen{n}_unique.list').read_text().splitlines():
  nm,NN,*Cs=line.split();N=int(NN)
  if N>n+maxD:continue
  c=sorted(map(int,Cs),key=lambda x:(x.bit_count(),x));sets=set(c);D={v:i for i,v in enumerate(c)};A=[]
  for i,j in combinations(range(11),2):
   seq=[x^(1<<i|1<<j)if (x>>i^x>>j)&1 else x for x in c]
   if set(seq)==sets:A.append([D[x]for x in seq])
  K.append((nm,c,A))
 with open(out,'w')as f:
  f.write('\n'.join(pr)+'\n');print(len(K),file=f)
  for nm,c,gs in K:
   print(nm,len(c),*c,len(gs),file=f)
   for g in gs:print(*g,file=f)
 print('target',n,'at most circuits',n+maxD,'distinct positive dictionaries',len(K),flush=True)
if __name__=='__main__':mk(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
