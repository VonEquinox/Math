"""Lossless quotient of the virtual sheet placements by exact double-unit signed incidences. The optional labelled S4 action on the quotient may be used in lieu of quotienting any positive-excess bucket; never both."""
from ast import literal_eval
from itertools import permutations
from pathlib import Path
import sys
p=Path(__file__).resolve().parent;D=p/'h2single';out=p/'h2singlefast';out.mkdir(exist_ok=True);co=[literal_eval(l)for l in(D/'rows.txt').read_text().splitlines()];ix={c:i for i,c in enumerate(co)};G=[(0,1,2,*v)for v in permutations((3,4,5,6))];action=[[ix[tuple(c[j]for j in g)]for c in co]for g in G];assert len(action)==24
s=(p/'cut_fast_virtual.cpp').read_text().replace('vector<S>virt;int ga,gb;','vector<S>virt;vector<int>vcan;int ga,gb;')
a='if(i==10){assert(!c);for(uint32_t j=0;j<virt.size();j++)cb(Item{virt[j],j});return;}';assert a in s;s=s.replace(a,'if(i==10){if(c){for(int j:vcan)cb(Item{virt[j],uint32_t(j)});}else{for(uint32_t j=0;j<virt.size();j++)cb(Item{virt[j],j});}return;}')
a='double v=g==10?1.:double(t)/ord[sz[g]][mult[g]];';assert a in s;s=s.replace(a,'double v=g==10?double(t)/vcan.size():double(t)/ord[sz[g]][mult[g]];')
a='for(auto&v:virt)read(f,v);int n;f>>n;';assert a in s;s=s.replace(a,'for(auto&v:virt)read(f,v);int nc;f>>nc;vcan.resize(nc);for(int&j:vcan)f>>j;assert(nc>0&&nc<=nv);int n;f>>n;')
(p/'cut_compact_mitm.cpp').write_text(s)
jobs=[int(i) for i in(D/'jobs.txt').read_text().split()]
weights=[]
for u in jobs:
 pr=D/f'f{u}';dest=out/f'f{u}';ls=Path(str(pr)+'-mitm.in').read_text().splitlines();raw=Path(str(pr)+'-specials.txt').read_text().splitlines();nv,ga,gb=map(int,ls[73].split());assert nv==len(raw);sigs=ls[74:74+nv];uni=sorted(set(sigs));I={s:j for j,s in enumerate(uni)};rawby=[[]for _ in uni]
 for j,s in enumerate(sigs):rawby[I[s]].append(j)
 keys=[(t[0],tuple(sorted(t[1:])))for l in raw if(t:=tuple(map(int,l.split())))];idk={t:j for j,t in enumerate(keys)};assert len(idk)==nv
 orb=[];seen=set()
 for j,ii in enumerate(rawby):
  if j in seen:continue
  b,z=keys[ii[0]];obs={I[sigs[idk[g[b],tuple(sorted(g[i]for i in z))]]]for g in action};assert j in obs and not(seen&obs);seen.update(obs);orb.append(min(obs))
 assert len(seen)==len(uni);rem=ls[74+nv:];ep=int(rem[0]);weights.append((ep*len(uni)/len(orb),u))
 Path(str(dest)+'-mitm.in').write_text('\n'.join([*ls[:73],f'{len(uni)} {ga} {gb}',*uni,str(len(orb)),' '.join(map(str,orb)),*rem])+'\n')
 Path(str(dest)+'-expand.in').write_text('\n'.join([str(len(uni)),*[' '.join(map(str,[len(v),*v]))for v in rawby]])+'\n');print('family',u,'from raw virtual',nv,'to signed',len(uni),'S4 virtual orbits',len(orb),'positive profiles',ep,flush=True)
(out/'jobs.txt').write_text(' '.join(str(u)for _,u in sorted(weights,reverse=True))+'\n')
