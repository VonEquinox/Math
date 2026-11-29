"""Independently link every byte-for-byte original N=37 nine-axis coefficient-source record. Check disjoint native block proof at raw slot level and all exact true mask choices. Weak native NONE certificates may cover supersets of marks; exact-status NONE only covers the indicated full true set under actual equal-slot swaps. Recheck fixed-status contraction lists before accepting open-ended incremental runs."""
from original_n39_ledger import *
from nine37_joint_status_ledger import collect
from itertools import combinations
import sys
def audit(require=False,snap=False):
 T=h/'nine_true_top';q=json.load(gzip.open(T/'blockmarks_n37.gz','rt'));pr=json.load(gzip.open(T/'blockproof_n37.gz','rt'));status=json.load((T/'status37.json').open());R={int(x[0]):tuple(x[1:])for l in(h/'nine_allpure/byN/n37.dat').open()if(x:=l.split())};b=json.load((T/'run37.json').open());dic={i:(n,v)for i,m,n,z,*v in b};assert len(R)==6497 and set(R)==set(map(int,status));assert len(dic)==4919 and set(dic)=={int(i)for i,s in status.items()if not s};assert set(dic)==set(map(int,q))
 for tok,vs in q.items():
  i=int(tok);n,rec=dic[i];line=rec[0].split();C=list(map(int,line[2:2+n]));gg=int(line[2+n]);gs=[list(map(int,u.split()))for u in rec[1:gg+1]];Sh=[j for j,c in enumerate(C)if c.bit_count()==3];assert all(C[j].bit_count()in(3,4)for j in range(n));blocks=pr[tok];M0=0;lookup={s[0]for s in vs};assert len(blocks)==len(Sh)-10
  for m in blocks:
   assert m and not(m&M0);M0|=m;orb={m};seen=set()
   while orb-seen:
    for s in orb-seen:
     seen.add(s)
     for g in gs:orb.add(sum(1<<g[u]for u in Sh if s>>u&1))
   assert orb&lookup
  assert M0==sum(1<<j for j in Sh)
 J=json.load((T/'exactstatus37.json').open())
 for w,F in J.items():
  i=int(w);n,rec=dic[i];v=rec[0].split();C=list(map(int,v[2:2+n]));gg=int(v[2+n]);gs=[list(map(int,s.split()))for s in rec[1:gg+1]];Sh=[j for j,c in enumerate(C)if c.bit_count()==3];exp={sum(1<<j for j in c)for k in range(11,len(Sh)+1)for c in combinations(Sh,k)};seen=set()
  for m in F:
   orb={m}
   for g in gs:orb|={sum(1<<g[j]for j in Sh if o>>j&1)for o in orb}
   assert not(orb&seen);seen|=orb
  assert exp==seen
 V,B0=collect();raw=set(R);static={int(i)for i,s in status.items()if s};raw-=static;blocks=blockcert(T,'n37');w0=len(raw);raw-=blocks;nblock=w0-len(raw);w0=len(raw);raw-=B0;nmarks=w0-len(raw)
 g={int(a[0]):sum(z=='0'for z in a[4:])for l in(h/'nine_nondouble/charts.dat').open()if(a:=l.split())};old={i for i in raw if g[int(R[i][0])]<=7};raw-=old;before=len(raw)
 for k in(0,1):
  E={int(a[0]):tuple(a[1:])for l in(D/f'type{k}.dat').open()if(a:=l.split())};r=set(ledger(k))-marked(D,f'e{k}')-blockcert(D,f'e{k}');r-=marked(D,'e1m')if k else set();known={c for j,c in E.items()if j not in r};raw={i for i in raw if R[i]not in known}
 print('N37 fresh complete source/branch linkage: 6497 physical signed coefficient charts; original static',len(static),'independently restored block disjunction excludes',nblock,'strong union of exact-status/true weak marks excludes further',nmarks,'previous all<=7 incidence lower layer',len(old),'previous EXACT identical source records with other independently tested 8-triple frontier',before-len(raw),'remaining',len(raw),sorted(raw)[:60],flush=True)
 if snap:(T/'audited37_remainder.json').write_text(json.dumps(sorted(raw)))
 if require:assert not raw;print('PASS all 6497 N37 models; nine transverse directions in an original 11-slot, six-dimensional outer coefficient N<=36. This does not exclude width eleven in general.')
if __name__=='__main__':audit('--closed'in sys.argv,'--snapshot'in sys.argv)
