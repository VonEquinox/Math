from pathlib import Path
from itertools import product,combinations,permutations
import subprocess,re,sys,tempfile,json,gzip
from collections import Counter
P=Path(__file__).resolve().parent;D=P/'ten_ten'
def run():
 mx=max(sum(s[a]==s[c]!=s[b]for a,b,c in combinations(range(5),3))for s in product([-1,1],repeat=5));assert mx==5
 cases={(q,r,s,p)for q in range(3)for r in range(max(0,q-1),q+1)for s in range(7)for p in range(min(s,2)+1)if q+r+s+p>=11};assert cases=={(2,1,6,2),(2,2,5,2),(2,2,6,1),(2,2,6,2)};num={};mixedTemplates=0
 for V,upper in [([(2,1),(1,1),(1,1),(2,0)],19), ([(2,1),(1,1),(1,1),(1,1)],18), ([(2,1),(1,1),(1,1),(1,0),(1,0)],21)]:
  ss=[]
  for pp in set(permutations(V)):
   for sg in product(range(2),repeat=len(V)):
    w=[t[::-1]if a else t for t,a in zip(pp,sg)];ss.append(2+sum(a*b for a,b in w)+sum(w[i][0]*w[j][1]*w[k][0]+w[i][1]*w[j][0]*w[k][1]for i,j,k in combinations(range(len(V)),3)))
  assert max(ss)==upper
 print('PASS if last two projected singles remain separate/meet same sign/meet opposite: 21/19/18. Three real off-A + genuine eight-heavy K2,4 transfers to complete <=21 obstruction even on the one-rich ten-triple stratum.',flush=True)
 for m in (0,1):
  nm='mix'if m else'pure'
  for a in range(0 if m else 1,5):
   reverse=(D/f'ind_{m}_{a}.log').read_text().splitlines();assert len(reverse)==5;nr=0
   for e in range(5):
    raw=(D/f'source_{nm}_a{a}_e{e}.dat').read_text().splitlines();ans=(D/f'geos_{nm}_a{a}_e{e}.gp').read_text().splitlines();assert reverse[e].startswith('PASS independent')and int(reverse[e].split()[-1])==len(raw)
    if m:mixedTemplates+=len(raw)
    chk=(D/f'gp_{nm}_a{a}_e{e}.log').read_text();assert f'solutions {len(ans)} exact' in chk and 'with no cutoff'in chk;nr+=len(ans)
   num[m,a]=nr
 W=json.load(gzip.open(D/'native.gz','rt'));hist=Counter()
 for i,nsh,n,T,w,g in W:
  C=list(map(int,T[0].split()[1:1+nsh]));b=sum(1 for c in C if c&1);hist[nsh-b,b,nsh]+=1
 assert hist=={(8,3,11):341,(8,4,12):17};print('PASS in ALL 358 classes with >=30 potential native vertices exactly EIGHT of the ten geometric lines are positive, 341 three-heavy and 17 four-heavy.',flush=True)
 assert mixedTemplates==0 and [num[0,a]for a in range(1,5)]==[0,0,2060,826];print('PASS all ten-simple geometric lines with ten directions: ZERO opposite-source partial sign templates before GP, all true physical cases must both repeat same orientation. Pure A geometric degrees 1,2,3,4 give',num,'complete raw tables; rank/positive circuit bound N<=37 (further independent pure verification). Other one-rich and unconditional xc not closed.',flush=True)
if __name__=='__main__':run()
