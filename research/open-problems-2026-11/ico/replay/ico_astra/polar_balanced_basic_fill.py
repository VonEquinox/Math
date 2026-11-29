"""Complete, exact basic Γ0 atom fills of each polar slack column. Any sum y of fully balanced marked labels satisfies both y and S_j-y in Γ0. If only a subset of Γ0 rays can enter the marked sum, a cell is saturable iff some basic fill covers it entirely with those permitted atoms."""
from polar_rankone_four_line import pre,S,O,ref,h,sumq,mul,sign
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
import subprocess,json

def run():
 _,_,m,R=pre([]);n=len(R);assert n==72;xs=[];out=[];allfill=[]
 for j in range(32):
  ck=sum(1<<i for i in range(30)if S[i][j]!=O);L=[k for k,s in enumerate(m)if not(s&~ck)];ix=ref([R[k]for k in L])[0];d=len(ix);assert len(ref([R[k]for k in L]+[tuple(s[j]for s in S)])[0])==d
  s=' '.join(str(t)for i in ix for v in [R[k][i]for k in L]+[S[i][j]]for t in v);xs.append(f'{len(L)} {d} '+s+'\n');out.append((L,ix))
 pp=subprocess.run(['/tmp/ico_polbase'],input=''.join(xs),text=True,check=True,capture_output=True).stdout.splitlines();z=0
 for j,(L,ix)in enumerate(out):
  n,d,k=map(int,pp[z].split());z+=1;assert n==len(L)and d==len(ix);lots=[]
  for _ in range(k):
   u=list(map(Q,pp[z].split()));x=list(zip(u[::2],u[1::2]));z+=1;assert len(x)==n and all(sign(a)>=0 for a in x);a=[(t,lam)for t,lam in zip(L,x)if lam!=O];assert all(sumq(mul(R[t][i],b)for t,b in a)==S[i][j]for i in range(30));lots.append(a)
  tag={sum(1<<b for b,a in p)for p in lots};assert len(tag)==k;allfill.append({'rays':L,'fills':[[[u,str(a),str(b)]for u,(a,b)in p]for p in lots]});print('column',j,'allowed',n,'rank',d,'distinct exact basic fills',k,'cardinalities',dict(Counter(map(len,lots))),flush=True)
 assert z==len(pp);(h/'polar_balanced_basic_fills.json').write_text(json.dumps({'row_masks':m,'columns':allfill},separators=(',',':'))+'\n');print('PASS exact basic representations, all 32 targets, each returned fill checked on all 30 rows.',flush=True)
if __name__=='__main__':run()
