"""Cold link auditor covering every original nine-axis model with 39 or 40 positive circuits. Restores positive marks directly from source masks and checks two independently exhaustive disjunction styles. All lists must close using true physical programs; cutoffs excluded."""
from full_nine_frontier import *
from original_n39_ledger import blockcert
from itertools import combinations
def verify():
 T=h/'nine_true_top';a0=json.load((T/'status40.json').open());Q=json.load((T/'run40.json').open());m={}
 for i,s,n,t,*u in Q:
  assert n==40;m.setdefault(i,set()).add(s)
 for f in T.glob('actual40_*.log'):
  for l in f.open():
   q=l.split()
   if q and q[-1]=='NONE':tag,i,s=q[0].split('_');assert tag=='sev40';m[int(i)].discard(int(s))
 r={i for i,ss in m.items()if ss};sx=marked(T,'n40');assert r<=sx and set(m)=={int(i)for i,s in a0.items()if not s};print('N=40',len(a0),'genuine source contractions',len(a0)-len(m),'ordinary true complete disjunction exclusions',len(m)-len(r),'initial literal native alternatives covered by final true-mask family',len(r),'remainder 0',flush=True)
 q=json.load(gzip.open(T/'blockmarks_n39.gz','rt'));p=json.load(gzip.open(T/'blockproof_n39.gz','rt'));s0=json.load((T/'status39.json').open());assert set(q)=={k for k,r in s0.items()if not r};w0=json.load((T/'run39.json').open());r0={w[0]:w for w in w0}
 for tok,V in q.items():
  i=int(tok);_,m,n,t,*v=r0[i];a=v[0].split();cir=list(map(int,a[2:2+n]));ng=int(a[2+n]);gs=[list(map(int,u.split()))for u in v[1:ng+1]];st=[j for j,c in enumerate(cir)if c.bit_count()<4];assert all(cir[j].bit_count()==3 for j in st);b=p[tok];cover=0;branch={z[0]for z in V};assert len(b)==len(st)-10
  for zz in b:
   assert not cover&zz and zz;cover|=zz;orb={zz};old=set()
   while old!=orb:
    old=set(orb)
    for x in old:
     for perm in gs:orb.add(sum(1<<perm[j]for j in range(n)if x>>j&1))
   assert orb&branch
  assert cover==sum(1<<j for j in st)
 ex0=blockcert(T,'n39');x=marked(T,'n39');und={int(i)for i in q}-ex0-x
 # Direct N39 gateway can also rely on ALL <=7 source geometry already independently closed, and exact full 8-source logs for a byte-for-byte identical data record.
 R={int(a[0]):tuple(a[1:])for l in(h/'nine_allpure/byN/n39.dat').open()if(a:=l.split())};geom={int(a[0]):sum(v=='0'for v in a[4:])for l in(h/'nine_nondouble/charts.dat').open()if(a:=l.split())};lo={i for i in und if geom[int(R[i][0])]<=7};und-=lo
 for k in(0,1):
  L={int(a[0]):tuple(a[1:])for l in(D/f'type{k}.dat').open()if(a:=l.split())};r=set(ledger(k))-marked(D,f'e{k}')-blockcert(D,f'e{k}');r-=marked(D,'e1m')if k else set();known={v for i,v in L.items()if i not in r};und={i for i in und if R[i]not in known}
 print('N=39',len(s0),'static',len(s0)-len(q),'native complete pure block masks',len(ex0),'final true marked relabellings incl possible redundancies',len(x),'checked earlier lower-collinearity native intersection',len(lo),'unresolved',len(und),flush=True);assert not und;print('PASS all 39 and 40 original nine-axis cases; every relabelled block complete, no open cutoff credited. Total N<=38 now.',flush=True)
if __name__=='__main__':verify()
