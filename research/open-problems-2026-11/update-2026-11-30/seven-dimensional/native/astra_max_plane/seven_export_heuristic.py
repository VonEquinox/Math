"""Recheck a plane candidate independent of construction. Accept and export only actual geometric covers."""
from pathlib import Path
import sys,json
from collections import Counter
R=Path(__file__).parent
def export(k,m,f):
 lines=Path(f).read_text().splitlines();assert lines[0]=='0'and len(lines)==m+1;C=Counter(tuple(map(int,l.split()))for l in lines[1:])
 assert all(len(a)==9 and a[0]>0 and sum(a[1:])==a[0]*2 for a in C)
 h=[sum(c for a,c in C.items() if sum(a[j+1]for j in range(7)if x>>j&1)==a[0])for x in range(128)]
 assert h[0]==0 and min(h[1:])>=k and sum(C.values())==m
 D=dict(n=7,k=k,m=m,planes=[dict(den=a[0],normal=a[1:8],mult=c)for a,c in sorted(C.items())])
 (R/'certificate_examples'/('small7_k%d_m%d_native.json'%(k,m))).write_text(json.dumps(D,separators=(',',':'))+'\n')
 print(k,m,sorted(Counter(h[1:]).items()),sorted(C.items()))
if __name__=='__main__':export(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])
