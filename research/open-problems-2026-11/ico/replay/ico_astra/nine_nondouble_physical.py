"""All nine-direction original configurations not having at least one pure doubled ray and another doubled projective direction: a pure triple, a 2/1 triple, or two opposite pairs. Each is a complete stratum over all true projective triples, no symmetry of the outer. h actual>=11. Stage covers global folded placement oracles but we report only literal NONE on all necessary cases."""
from pathlib import Path
import sys,os,json,gzip
import nine_seven_physical as sev
h=sev.h;O=h/'nine_nondouble';sev.O=O
def prep():
 from collections import Counter
 R={i:list(map(int,l.split()[2:]))for i,l in enumerate((O/'rankcharts.dat').open())};L=[];tags={};ctx={}
 for l in (O/'charts.dat').open():
  t=l.split();ctx[int(t[0])]=(int(t[2]),int(t[3]))
 for l in (O/'reduced.dat').open():
  t=l.split();d=[ord(s)-97 for s in t[4]]
  tag=','.join('-'.join(map(str,sorted((a,b),reverse=True)))for a,b in zip(d[::2],d[1::2])if a+b>1)
  i,typ,Z=sev.mk(l,R,9);assert not typ and Z;L.extend(Z);tags[i]=(ctx[int(t[1])],tag,int(t[6]))
 (O/'structure9.json').write_text(json.dumps({i:''for i in tags},separators=(',',':')))
 (O/'shapes.json').write_text(json.dumps(tags,separators=(',',':')))
 with gzip.open(O/'input9.json.gz','wt')as f:json.dump(L,f,separators=(',',':'))
 print('PASS complete non-pure-double source models',len(tags),'marked single-source disjunctions',len(L),'by source kind, number of projective triples, positive shorts',dict(Counter((k,n[0],j)for n,k,j in tags.values())),flush=True)
if __name__=='__main__':
 if len(sys.argv)==1:prep()
 elif sys.argv[1]=='--summary':sev.tally(9)
 else:sev.run(9,*map(int,sys.argv[1:]))
