"""For each true 11-slot six-dimensional source and each genuinely physical quotient axis q, the intermediate T=(P+Rq)∩outer is an actual four-dimensional section, with its own old native defect vector A projected on q and with a TRUE width<=11 extension. Its number of vertices is bounded by the exact positive minimal supports of the coefficient simplex in R³/Rq. Apply ALL priors: T≥18; if |T|=18 exactly 5 defect vertices; if ≤19 at least4; ≤3 true defects needs≥20. Q-twist unused/non-genuine markings never assumed positive."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import json,sys
T=Path(__file__).resolve().parent/'nine_true_top';h=T.parent
def main():
 n=38;x=json.load((T/'run38.json').open());R={int(l[0]):l for z in(h/f'nine_allpure/byN/n{n}.dat').open()if(l:=z.split())};P=set(json.load((T/'pending38_final.json').open()));JJ=json.load((T/'exactstatus38.json').open())
 for nm in('exactstatus38_static.json','exactstatus38_virtual.json'):
  if(T/nm).exists():JJ.update(json.load((T/nm).open()))
 zs={int(R[i][1])for i in JJ if False};zs={int(R[i][1])for i in P};rk={j:list(map(int,y.split()[2:]))for j,y in enumerate((h/'nine_one_opp/rankcharts.dat').open())if j in zs};tr=list(combinations(range(9),3));C2=list(combinations(range(11),2));C3=list(combinations(range(11),3));out={};hist=Counter();why=Counter();best=60;ctx={}
 for i,m,n,ng,*v in x:
  if i not in P or i in out:continue
  st=R[i];raw=dict(zip(tr,rk[int(st[1])]));G=[(j//2,1-2*(j%2))for j,t in enumerate(st[4])for _ in range(ord(t)-97)];C=list(map(int,v[0].split()[2:2+n]));short=sum(c.bit_count()==3 for c in C);data=[]
  for q in range(9):
   def d(j,k):
    a,s=G[j];b,t=G[k];return raw.get(tuple(sorted((q,a,b))),0)*(-1 if ((q>a)+(q>b)+(a>b))%2 else 1)*s*t
   dd=[[d(j,k)for k in range(11)]for j in range(11)];single=sum(a==q for a,s in G);op=0
   for j,k in C2:
    if G[j][0]==q or G[k][0]==q or dd[j][k]:continue
    p=next(t for t in range(11)if dd[j][t]);op+=dd[j][p]*dd[k][p]<0
   tri=sum(bool(dd[j][k] and dd[j][k]==dd[k][l]==dd[l][j])for j,k,l in C3);U=single+op+tri;zero=sum(1<<j for j,c in enumerate(C[:short])if not any(dd[a][b]for a,b in C2 if c>>a&1 and c>>b&1));data.append((q,U,zero));best=min(best,U)
  ok=[]
  for F in JJ[str(i)]:
   st0=None
   for q,U,z in data:
    d=(F&~z).bit_count()
    if U<18 or U==18 and d!=5 or U<=19 and d<=3:st0=f'{U}/{d}';break
   if not st0:ok.append(F)
   else:why[st0]+=1
  out[i]=ok;hist[len(JJ[str(i)]),len(ok)]+=1
 (T/'exactstatus38_fourD.json').write_text(json.dumps(out,separators=(',',':')));print('PASS all true projected planar coefficient circuits and physical residual count for actual four-sections, sources',len(out),'complete exclusions',sum(not s for s in out.values()),'initial true statuses',sum(len(JJ[str(i)])for i in out),'left',sum(map(len,out.values())),'min raw envelopes',best,'rules fired',dict(why),'hist',dict(sorted(hist.items())),flush=True)
if __name__=='__main__':main()
