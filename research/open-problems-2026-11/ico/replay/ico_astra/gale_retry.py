'''Keep only named unresolved dictionaries at a specified lower bound for deterministic high-depth replay.'''
from pathlib import Path
import sys
def go(n,m):
 x=Path(f'/tmp/ico_gald{n}.dat').read_text().splitlines();q=int(x[2]);i=3+q;p=x[:i];num=int(x[i]);i+=1;want={t.split()[0]for t in Path(f'ico_astra/gale_degen{n}run.log').read_text().splitlines()if t.endswith('OPEN')and int(t.split()[3])<=m};A=[]
 for h in range(num):
  s=x[i].split();N=int(s[1]);gc=int(s[2+N]);end=i+1+gc
  if s[0]in want:A.append(x[i:end])
  i=end
 Path(f'/tmp/ico_degen{n}retry.dat').write_text('\n'.join(p+[str(len(A))]+[v for g in A for v in g])+'\n');print('retry',n,m,len(A))
if __name__=='__main__':go(int(sys.argv[1]),int(sys.argv[2]))
