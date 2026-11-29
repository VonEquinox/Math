"""Ten axes, nine triples, sole remaining four-rich V-containing branch after projected four-section cap. Every positive short is genuine, three outside doubled axis A. Rich/heavy four positive pairs produce a complete K2,4 marked subgraph. Even without optimality a transport of shared endpoint faces must retain all its six distinct endpoints: identifying same signed endpoints makes two distinct natives the zero-level contact of the very same cross pair. Finite source slope extremal enumeration includes width 21, not only minimizers."""
from original_twodef_width20_locus import *
from original_balanced_low_endpoint import G as GS
from collections import Counter
from pathlib import Path
from fractions import Fraction
D0=h/'ten_nine'
def run():
 grp=[tuple(g[32+i]for i in range(30))for g in GS];out={};raw0=Counter();hit=Counter()
 for k in ('0_6_9','0_8_17','0_8_20','0_18_21'):
  d=tuple(map(int,k.split('_')));raw=json.load((h/f'original_small_{k}_basis.json').open());I=[j for j,_ in raw];g=[[[tuple(map(Q,t))for t in row]for row in v]for j,v in raw];verify=Counter()
  for l in(h/f'original_small_{k}.log').open():
   if not l.startswith('test '):continue
   a=l.split();wd=int(a[1]);
   if wd>21:continue
   zz=list(map(Q,a[2:10]));be=tuple(zip(zz[::2],zz[1::2]));E,_=geom(be,I,g);verify[wd]+=1;assert len(E)==27 and len(set(E))==27
   for sd in(0,1):
    C={}
    for i,s in enumerate(E):C.setdefault(s[sd],{})[s[1-sd]]=I[i]
    for p,q in combinations(C,2):
     for v in combinations(set(C[p])&set(C[q]),4):
      u=sorted([*d,*(C[p][i]for i in v),*(C[q][i]for i in v)]);assert len(set(u))==11;can=min(tuple(sorted(z[j]for j in u))for z in grp);out.setdefault(can,[]).append([k,wd]);hit[k,wd]+=1
  assert {(u,v)for u,v in verify.items()}==({'0_6_9':{(20,1)},'0_8_17':set(),'0_8_20':{(20,3)},'0_18_21':{(20,1),(21,3)}}[k]);raw0.update({(k,z):v for z,v in verify.items()})
 d={str(sum(1<<i for i in k)):v for k,v in out.items()};(D0/'rich_gamma11.json').write_text(json.dumps(d,separators=(',',':')));print('PASS native triple ray transport <=21',dict(raw0),'actual K2,4 events',dict(hit),'original full eleven-defect orbits',len(d),'masks',list(d),flush=True)
if __name__=='__main__':run()
