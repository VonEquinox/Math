"""Recover all surviving physical label assignments over Q(phi). Check every already formed cross against every facet of the **real** original. Partial placements are retained, never exported as complete witnesses."""
import sys,json
from pathlib import Path
d=Path(__file__).resolve().parent;sys.path.insert(0,str(d.parent))
from original16_exact_finish import exact,P,group,Counter,defaultdict,enc,scale,mul,plus,minus,div,sign,O,Qkey
from itertools import permutations
from functools import lru_cache
def run():
 lookup={r[5]:r for r in json.loads((d/'catalog.json').read_text())if r[4]==4};seq=[list(map(int,l.split()))for l in(d/'prog4.dat').open()];G=group();maps=defaultdict(dict);ih=Counter()
 for line in(d/'mod-labels.dat').open():
  j,r,c,*z=map(int,line.split());assert len(z)==r*c;v=tuple(x for x in z if x>=0);D={tuple(g[x]for x in v)for g in G};t=min(D);ih[j]+=1;maps[j].setdefault(t,[z[i*c:(i+1)*c]for i in range(r)])
 print('raw mod & exact golden labels under physical H3',sum(ih.values()),sum(len(s)for s in maps.values()),'chart count',len(maps),flush=True)
 hist=Counter();yes=[];full=[]
 for j,by in sorted(maps.items()):
  ii,p,q,n,*zz=seq[j];assert ii==j;st=list(zip(zz[::2],zz[1::2]));z,p0,q0,row,size,_,rr,cc=lookup[j];assert (p,q)==(p0,q0)and n==len(st);hh=Counter()
  for ind,(t,M)in enumerate(by.items()):
   typ,X=exact(M,st);hh[typ]+=1;hist[typ]+=1
   if X is not None:
    mask=len(set(x for u in M for x in u if x>=0));assert mask<=30-z
    label='full'if rr+cc==p+q else 'partial'
    if label=='full':assert mask==30-z
    if label=='full':full.append((j,ind))
    yes.append(dict(j=j,ind=ind,state=label,z=z,p=p,q=q,M=M,X=[[enc(t0)for t0 in H]for H in X]))
  print('exact physical metric verdict chart',j,'z,p,q & attained closure sizes',z,p,q,rr,cc,'label orbits',len(by),hh,flush=True)
 (d/'yes-labels.json').write_text(json.dumps(yes,separators=(',',':'))+'\n')
 print('PASS 17pt with >=5 physical native vertices: all graph shape tests/reconstructions, exact aggregate',hist,'complete YES',len(full),'partial possible',len(yes)-len(full),'YES shapes',sorted({v['j']for v in yes}),'complete shapes',sorted({j for j,x in full}),flush=True)
if __name__=='__main__':run()
