"""Deduplicate actual original nine-axis sources across the rank-chart front and total-circuit front by ENTIRE 11-slot source record (not by unrelated local index). Do not use circular conclusions. A cutoff never counts. Star proof requires binomial-exhaustive 30-native representatives. Only count signed alternatives when ALL physically admissible options have NONE."""
from nine_eight_ledger import *
def marked(T,key):
 f=T/f'exact_marks_{key}.gz'
 if not f.exists():return set()
 out={int(i):{u[0]for u in a}for i,a in json.load(gzip.open(f,'rt')).items()}
 for p in T.glob(f'exactmarks_{key}_*.log'):
  for l in p.open():
   s=l.split()
   if s and s[-1]=='NONE':
    a,b,c=s[0].split('_');assert a==key;b,c=int(b),int(c);out[b].discard(c)
 return {j for j,v in out.items()if not v}
def main():
 known=set();groups=[];info=[]
 for k in [0,1]:
  z=ledger(k);L={int(a[0]):tuple(a[1:])for l in(D/f'type{k}.dat').open()if(a:=l.split())};s=set(z)-marked(D,f'e{k}')-(marked(D,'e1m')if k==1 else set());known.update(L[a]for a in L if a not in s);groups.append((L,s))
 T=h/'nine_true_top';L={int(a[0]):tuple(a[1:])for l in(h/'nine_allpure/byN/n40.dat').open()if(a:=l.split())};S={};B=json.load((T/'run40.json').open())
 for r in B:S.setdefault(r[0],set()).add(r[1])
 for p in T.glob('actual40_*.log'):
  for l in p.open():
   a=l.split()
   if a and a[-1]=='NONE':t,i,m=a[0].split('_');assert t=='sev40';S[int(i)].discard(int(m))
 static=json.load((T/'status40.json').open());assert len(L)==len(static)and set(S)=={int(i)for i,r in static.items()if not r};R={i for i,v in S.items()if v}-marked(T,'n40')
 # Whole ≤7-geometric-triples results and all 8 routes already result in physical exclusions of a source body.

 charts={int(a[0]):sum(u=='0'for u in a[4:])for l in(h/'nine_nondouble/charts.dat').open()if(a:=l.split())}
 R={i for i in R if charts[int(L[i][0])]>=8 and L[i]not in known};known.update(L[i]for i in L if i not in R);print('FULL N40',len(L),'distinct actual geometry+complete signed/native exclusions',len(L)-len(R),'remain',len(R),'geometric triples',dict(Counter(charts[int(L[i][0])]for i in R)));(T/'pending40_final.json').write_text(json.dumps(sorted(R)))
 for k,(L,s)in enumerate(groups):
  remain={i for i in s if L[i]not in known};pure={int(q[1]):q[2]for l in(D/'origin.dat').open()if(q:=l.split())and int(q[0])==k};print('EIGHT eight-collinearity only, four-axis planes',k,'TOTAL',len(L),'excluded',len(L)-len(remain),'REMAIN',len(remain),'sign types',dict(Counter(pure[i]for i in remain)),'circuits',dict(sorted(Counter(int(L[i][4])for i in remain).items())));(D/f'finalpending{k}.json').write_text(json.dumps(sorted(remain)))
if __name__=='__main__':main()
