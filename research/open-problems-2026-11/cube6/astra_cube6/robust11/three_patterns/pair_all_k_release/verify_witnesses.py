"""No solver, floats, or third-party modules. Verify every small sharp upper and the infinite one-period induction from explicit integer sheets."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json,subprocess,sys
p=Path(__file__).resolve().parent;D=json.loads((p/'small_witnesses.json').read_text());S={int(k):v for k,v in D['strict'].items()};E={int(k):v for k,v in D['free_extra'].items()}
def F(k):return (29*k+11)//12+int(k%60 in {7,12,19,24,31,36,43,48})
def G(k):return F(k)+2*int(k in {1,2})+int(k in {3,4,9,11,14})
def G0(k):return G(k)+int(k in {16,26})
def chk(q,k,m,strict):
 assert len(q)==m and all(type(d)==int and d>0 and len(c)==7 and all(type(j)==int for j in c)and sum(c)==2*d for d,c in q)
 h=[sum(sum(c[j]for j in range(6)if s>>j&1)==d for d,c in q)for s in range(64)]
 assert h[0]==0 and min(h[s]for s in range(1,64)if s!=3)>=k and(not strict or h[3]==0)
 for i in range(7):
  a=[j for j in range(7)if i!=j]
  for n in range(7):
   for z in combinations(a,n):
    s=sum(1<<j for j in z);assert h[min(s,s^127)]==sum(sum((-1 if j in z else 1)*c[j]for j in range(7))==0 for d,c in q)
 return h[3],dict(sorted(Counter(h[s]for s in range(1,64)if s!=3).items()))
assert set(S)==set(range(1,27))and set(E)=={13,16,26}
for fn,rows in [('strictwalk13.out',S[13]),('plateau-unit.out',E[13])]:
 lines=(p/fn).read_text().splitlines();assert lines[0].startswith('TRUE 13 32')
 raw=[(t[0],tuple(t[1:]))for l in lines[1:]if(t:=list(map(int,l.split())))];assert Counter(raw)==Counter((d,tuple(c))for d,c in rows)
y13=[sum(sum(c[i]for i in range(6)if s>>i&1)==d for d,c in S[13])for s in range(64)]
tight=[v for v in range(1,64)if v!=3 and y13[v]==13];assert len(tight)==43
nr=[sum(sum(c[i]for i in range(6)if v>>i&1)==d for v in tight)for d,c in S[13]];assert min(nr)==9 and max(nr)==27 and sum(nr)==43*13
print('PASS the two displayed 13-fold lists equal the raw arrays. Removing any single strict row spoils at least nine constraints.')

for k in range(1,27):
 sh=chk(S[k],k,G0(k),True);fh=chk(E.get(k,S[k]),k,G(k),False);print('k',k,'G,G0=',G(k),G0(k),'free q/hist',fh,'strict q/hist',sh)
z=json.loads((p/'early_pair_threshold/certificates.json').read_text())
subprocess.run([sys.executable,'-B',p/'early_pair_threshold/verify.py',p/'early_pair_threshold/certificates.json'],check=True)
Z=json.loads((p/'early_pair_threshold/native_blocks.json').read_text());q=[(d,c)for d,c,n in Z['27']for _ in range(n)];hq=chk(q,27,F(27),False)
# 27 also needs a *strict* m=66 witness. The 27-seeded formula can use any strict additive certificate, computed here directly, independent of the free anchor.
blocks={t['k']:[(1,c)for c,n in t['hyperplanes']for _ in range(n)]for t in z['blocks']};allr={**S,**blocks}
def pad(t):
 if t in allr and len(allr[t])==F(t):return allr[t]
 for j in range(1,t):
  if j in allr and t-j in allr and len(allr[j])+len(allr[t-j])==F(t):return allr[j]+allr[t-j]
 raise AssertionError(('no strict upper',t))
# A direct strict k=27 source exists in the final recurrence even if omitted from strict primitive blocks.
if len(q)==F(27) and hq[0]==0:allr[27]=q
chk(pad(27),27,F(27),True)
print('PASS two exact pointwise upper tables, all seven charts. The appended strict complete 60-step period begins no later than 28; strict 27 separately certified.')
