from pathlib import Path
import sys
def go(n,lo,hi,a,b,out):
 t=Path(f'/tmp/ico_gall{n}.dat').read_text().splitlines();h=3+int(t[2]);i=h+1;grp=[]
 for _ in range(int(t[h])):
  x=t[i].split();N=int(x[1]);j=i+1+int(x[N+2]);v=sum(int(c).bit_count()<3 for c in x[2:2+N])
  if lo<=N<=hi and a<=v<=b:grp.append((N,v,x[0],t[i:j]))
  i=j
 grp.sort(key=lambda e:(e[0],-e[1],e[2]));Path(out).write_text('\n'.join(t[:h]+[str(len(grp))]+[x for *q,L in grp for x in L])+'\n');print('selected',len(grp),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:6]),sys.argv[6])
