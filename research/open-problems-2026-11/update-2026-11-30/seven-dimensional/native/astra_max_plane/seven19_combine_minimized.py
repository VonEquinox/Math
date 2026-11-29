"""Intersection of whole-M integer price residue tables, before a separate physical minimal-subcover test. Only omissions and coded geometric keys are combined: labelled orbit weights and free-slot numbers have to agree."""
from pathlib import Path
import sys
from seven19_response_minimal_terminal import check
def join(inp,p1,p2,out,k=12):
 def read(p):
  x=[tuple(map(int,l.split()))for l in Path(p).read_text().splitlines()];return {r[0]:r for r in x}
 a,b=read(p1),read(p2);both=sorted(a.keys()&b.keys());assert all(a[i]==b[i]for i in both);Path(out).write_text(''.join(' '.join(map(str,a[i]))+'\n'for i in both));z,c,lab=check(inp,out,int(k),False);print('integer physical keys intersection',len(both),'labelled',sum(a[j][2]for j in both),'remaining minimal high',len(z),z,flush=True);return z
if __name__=='__main__':join(*sys.argv[1:])
