"""Independent labelled audit input: keep the entire finite source-row list but remove every nonidentity group action. This is not a symmetry breaking assumption. Optionally reverse the list of sections to decouple adaptive search order."""
from pathlib import Path
import sys
def go(original,output):
 a=Path(original).read_text().splitlines();g,l,n,na,*rest=map(int,a[0].split());md=2+n;assert list(map(int,a[md].split()))==list(range(n));assert len(a)==md+na+1701;Path(output).write_text(' '.join(map(str,[g,l,n,1,*rest]))+'\n'+'\n'.join(a[1:md]+[a[md]]+list(reversed(a[md+na:])))+'\n')
if __name__=='__main__':go(*sys.argv[1:])
