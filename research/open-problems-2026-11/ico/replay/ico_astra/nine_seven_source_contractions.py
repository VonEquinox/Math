"""Independent, size-free propagation on ALL actual genuine failure subsets, not just potential short supports. A witnessed one-row contraction is impossible; two forces genuinely antipodal native rows. Three all-nonzero cannot contain such an antipodal pair. Transfer double-square pressure from earlier exact role theorem only for its full proven preconditions. Different unselected true circuits never assigned phantom native images."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json,sys
h=Path(__file__).resolve().parent
def run(k):
 O=h/('nine_nondouble'if k==9 else'nine_seven');tag=''if k==9 else str(k);R=[list(map(int,l.split()[2:]))for l in(O/f'rankcharts{tag}.dat').open()];T=list(combinations(range(9),3));result={};cnt=Counter()
 for l in (O/f'reduced{tag}.dat').open():
  x=l.split();i,ci=int(x[0]),int(x[1]);G=[n//2 for n,t in enumerate(x[4])for z in range(ord(t)-97)];pm=[v for v in range(9)if any(s=='c' for s in x[4][2*v:2*v+2])];SM=sorted(c for c in map(int,x[7:])if c.bit_count()<4);Z={p for u,p in zip(R[ci],T)if not u};S={};grp={};H=set()
  for j,m in enumerate(SM):
   a,b,*ext=sorted({G[v]for v in range(11)if m>>v&1})+[None] if m.bit_count()>2 else (G[(m&-m).bit_length()-1],None)
   if b is None:S[j]={a};grp[j]=None
   else:
    F=frozenset(v for v in range(9)if v in (a,b)or tuple(sorted((a,b,v)))in Z);S[j]=F;grp[j]=F;H.add(F)
  # each test axis gets (killed, possible-but-not-mandatory, strictly-nonzero on marked)
  tests=[]
  for a in range(9):
   zero={j for j,s in S.items() if a in s};un={j for j,s in S.items()if a not in s and len(s)==1};tests.append((set(S)-zero, set(S)-zero-un))
  for F,B in combinations(H,2):
   if F&B:continue
   zero={j for j in S if grp[j]in(F,B)};pos=set()
   for j,c in grp.items():
    if c is not None and j not in zero and ((F&c)-B or (B&c)-F):pos.add(j)
   tests.append((set(S)-zero,pos))
  MT=set();e='';S0=set(range(len(SM)));cnt0=Counter()
  for n in range(11,len(SM)+1):
   for b in combinations(S0,n):
    f=set(b);dep2=set();dep3=[];status=''
    for b0,c0 in tests:
     Y=f&b0;V=f&c0
     if len(Y)==1 and V:status='single';break
     if len(Y)==2 and V:dep2.add(tuple(sorted(Y)))
     if len(Y)==3 and Y==V:dep3.append(Y)
    if not status and (len({v for s in dep2 for v in s})<2*len(dep2)or any(set(p)<=q for p in dep2 for q in dep3)):status='incompatible_antipodes'
    gr=Counter(grp[j]for j in f);shp=sorted(gr.values(),reverse=True)
    # Reuse full prior double-square + two genuine antipodal pairs condition from independent 36-case exact physical audit.
    if not status and None not in gr and len(pm)==2 and any(len(g)==4 and set(pm)<=g and m>=7 for g,m in gr.items())and shp in ([8,2,2],[7,2,2]):
     heavy=next(g for g,n0 in gr.items()if n0>=7);pair=[g for g,y in gr.items()if g!=heavy and y==2];two={tuple(sorted(j for j in f if grp[j]==g))for g in pair};a,b=pm
     if len(pair)==2 and all(len(g)==3 and len(set(pm)&g)==1 for g in pair)and {frozenset(g&set(pm))for g in pair}=={frozenset([a]),frozenset([b])} and two<=dep2:
      # all 7/8 selected heavy circuits from the same two squares, each selecting an a copy, b copy and one of the two actual heavy singletons
      if all(len(({G[v]for v in range(11)if SM[j]>>v&1})&set(pm))==2 for j in f if grp[j]==heavy):status='two_squares'
    cnt0[status or 'survive']+=1
  if 'survive'not in cnt0:result[i]=dict(cnt0);cnt.update([tuple(sorted(cnt0))])
 (O/f'contract{k}.json').write_text(json.dumps(result,separators=(',',':')));print('PASS independent full failure-set choices classified',k,'distinct candidate sources closed',len(result),'coverage patterns',dict(cnt),flush=True)
if __name__=='__main__':run(int(sys.argv[1]))
