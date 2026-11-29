'''Select intact full raw-type records including true ray pairs and optional quotient rank table.'''
from pathlib import Path
import sys
def run(src,ns,out,lo,hi,restore):
 t=Path(src).read_text().splitlines();h=3+int(t[2]);i=h+1;S=[];allow=set(restore)
 while i<len(t):
  q=t[i].split();n=int(q[1]);j=i+int(q[n+2])+ns
  if lo<=n<=hi and (not allow or q[0]in allow):S.append(t[i:j])
  i=j
 Path(out).write_text('\n'.join(t[:h]+[str(len(S))]+[x for a in S for x in a])+'\n');print(src,'selected',len(S),flush=True)
if __name__=='__main__':run(sys.argv[1],int(sys.argv[2]),sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),sys.argv[6:])
