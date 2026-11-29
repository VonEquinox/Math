"""Frozen distinct source, not counts of programs or marked alternatives. Never credit timeout/CUTOFF. Star credits require exhaustive omission count from binomial formula, including failed native sites. Pure/one-mixed trace kept separately."""
from nine_eight_physical_front import *
from math import comb
def ncr(a,b):return comb(a,b)if 0<=b<=a else 0
def ledger(k,show=False):
 L={int(s[0]):(int(s[5]),int(s[6]))for l in(D/f'type{k}.dat').open()if(s:=l.split())};source={int(s[1]):s[2]for l in(D/'origin.dat').open()if(s:=l.split())and int(s[0])==k};p=json.load((D/f'proof{k}.json').open());need={i:set()for i in L if not p[str(i)]};raw=len(need);required={}
 for t in json.load(gzip.open(D/f'args{k}.gz','rt')):
  i,m,*u=t;need[i].add(m)
 assert all(need.values());required={i:s.copy()for i,s in need.items()};hits=0
 for f in D.glob(f'native{k}_*.log'):
  for l in f.open():
   s=l.split()
   if not s or s[-1]!='NONE':continue
   prefix,i,m=s[0].split('_');i,m=int(i),int(m);assert prefix==f'sev8{k}' and m in required[i];need[i].discard(m)
 for f in D.glob(f'star{k}_*.log'):
  for l in f.open():
   s=l.split()
   if not s or s[0]!='finished' or s[-1]!='NONE':continue
   i=int(s[1]);n,t=L[i];assert int(s[3])==n
   allowed=sum(ncr(t,j)*ncr(n-t,n-30-j)for j in range(0,min(n-30,t-11)+1));assert int(s[7])==allowed,(s,i,n,t,allowed)
   if i in need:need[i].clear()
 remain=sorted(i for i,S in need.items()if S);hs=Counter((source[i],L[i][0])for i in remain);print('NATIVE8',k,'whole',len(L),'static',len(L)-raw,'genuine exhaustive terminal passes + their necessary alternative unions',raw-len(remain),'REMAIN',len(remain),'pure-or-one-mixed',dict(Counter(source[i]for i in remain)),'N',dict(sorted(Counter(L[i][0]for i in remain).items())));(D/f'pending{k}.json').write_text(json.dumps(remain));return remain
if __name__=='__main__':ledger(0);ledger(1)
