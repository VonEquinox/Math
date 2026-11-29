"""Exact-true vs monotone weak mark disjunction fusion. A negative weak native search for marked M excludes every exact F superset of M, including F found under a different sound block disjunction. An exact-status negative never extends to a superset. All relabellings below are actual same-oriented duplicate permutations and/or fully rechecked native atlas isomorphisms. No assumption that an unmarked optional positive circuit is a true failure."""
from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
from itertools import combinations
import json
T=Path(__file__).resolve().parent/'nine_true_top'
def collect(useiso=True,verbose=False):
 X0=json.load((T/'run37.json').open());xs={};spec={};usedIso=False
 for i,m,n,ng,*v in X0:
  if i in xs:continue
  q=v[0].split();C=tuple(map(int,q[2:2+n]));h=sum(u.bit_count()<4 for u in C);assert all(t.bit_count()==3 for t in C[:h]);sw=[tuple(map(int,s.split()))[:h]for s in v[1:1+ng]];xs[i]=[C,h,sw]
 if useiso and (T/'Cnative37_ind.log').exists()and 'PASS' in (T/'Cnative37_ind.log').read_text():
  usedIso=True;g={int(q[0]):(int(q[1]),list(map(int,q[2:])))for l in(T/'n37Cmaps.dat').open()if(q:=l.split())}
 else:g={i:(i,list(range(11)))for i in xs}
 for i,(C,h,gs0)in xs.items():
  cls,p=g[i];vv=[sum(1<<p[j]for j in range(11)if c>>j&1)for c in C[:h]];v=sorted(vv,reverse=True);iv=[v.index(c)for c in vv]
  pi=[tuple(range(h))]
  for sw in gs0:pi+=list({tuple(sw[t]for t in sig)for sig in pi}-set(pi))
  spec[i]=cls,h,tuple(tuple(iv[s[j]]for j in range(h))for s in pi)
 @lru_cache(None)
 def can(i,f):
  cl,h,per=spec[i];assert 0<f<1<<h
  return frozenset(sum(1<<p[j]for j in range(h)if f>>j&1)for p in per)
 W=defaultdict(set);E=defaultdict(set);cs=Counter()
 disp=[('end37_*.log','end37',E),('routeHi37_*.log','rth37',E),('routeTrue37_*.log','rout37',E),('metricTrue37_*.log','met37',E),('adaptive37_*.log','aw37',W),('../ten_nine/k6Signs37.log','sns37',E),('h11Native37_*.log','sn37',E),('actual37_*.log','sev37',W),('blockmarks_n37_*.log','bn37',W),('exactmarks_n37_*.log','n37',W),('exactstatus37_*.log','xs37',E),('fused37*.log','xs37',E),('fusedK637*.log','xs37',E)]
 for nm,prefix,A in disp:
  for f in T.glob(nm):
   for l in f.open():
    q=l.split()
    if not q or q[-1]!='NONE' or len(q[0].split('_'))!=3:continue
    p,i,m=q[0].split('_')
    if p!=prefix:continue
    i,m=int(i),int(m);cl,h,gs=spec[i];A[cl]|=can(i,m);cs[p]+=1
 J=json.load((T/'exactstatus37.json').open())
 for s in ('exactstatus37_static.json','exactstatus37_virtual.json'):
  if (T/s).exists():J.update(json.load((T/s).open()))
 ret={};pre=0;pr=0;closed=set()
 for v,F in J.items():
  i=int(v);cl,h,_=spec[i];out=[];pre+=len(F)
  for m in F:
   alt=can(i,m)
   if alt&E[cl] or any((t&w)==w for t in alt for w in W[cl]):continue
   out.append(m)
  if not out:closed.add(i)
  pr+=len(out);ret[i]=out
 if verbose:print('PASS status-to-monotone certificate fusion actual source isometries',usedIso,'raw logs',dict(cs),'pre-geometry candidate statuses',pre,'remain',pr,'sources closed',len(closed),flush=True)
 return ret,closed
if __name__=='__main__':
 R,D=collect(verbose=True);J=set(json.load((T/'pending37_final.json').open()));print('previous pending',len(J),'after fused',len(J-D),'remaining exact alternatives',sum(len(R.get(i,[]))for i in J-D),'by cases',dict(Counter(len(R[i])for i in J-D)),flush=True);(T/'fused_status37.json').write_text(json.dumps({i:R[i]for i in J-D},separators=(',',':')))
