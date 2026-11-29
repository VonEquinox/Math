"""A physical submatrix with a DRAT-certified nonnegative-rank lower 10 must retain at least two of three marked labels claiming a width-eleven full factorization. Original 32x30/ polar30x32 masks are transposed. No partially used cell is made positive by this filter."""
from polar_ranktwo_three_forest import pre,ref,h,prlist,components,calc,S,O,reps,maxim
from deleted_ten_half import catalog
from collections import Counter
from functools import reduce
from operator import or_
import json,sys

def main():
 _,_,m,R=pre([]);B=[R[i]for i in ref(list(zip(*R)))[0]];H=sorted((b,a)for a,b in catalog());assert H;Cs=[];counts=Counter()
 for D,sz in reps(2):
  X=json.loads((h/('polar_ranktwo2_numeric_'+'_'.join(map(str,D))+'.json')).read_text());E=list(map(tuple,X['E']));ps=prlist(D);M={};local=[]
  for o in X['profiles']:
   ip=o['ip'];p=ps[ip];((d,q),)=components(D,p);F=calc(d,ip,q,B)['face_tuples'];single=[j for j in D if sum(bool(t>>j&1)for t in p)==1];single=[(sum(1<<i for i in range(30)if S[i][j]!=O),1<<j)for j in single];by={};drops=[]
   for a,faces in F:
    cs=faces+single;assert len(cs)==3;kill=next((u for u,(r,c)in enumerate(H)if sum(bool(m&r)and bool(n&c)for m,n in cs)<2),None);b=reduce(or_,(sum(1<<t for t,(i,j)in enumerate(E)if m>>i&n>>j&1)for m,n in faces),0);by.setdefault(b,[]).append((a,kill));
   old=list(map(int,o['old']));reject=[]
   for ix,b in enumerate(old):
    a=[f for z,g in by.items()if not(z&~b)for f in g];assert a
    if all(v is not None for n,v in a):reject.append(ix)
   local.append((ip,reject));print('D',D,'true 3-slot mark',ip,'all golden faces',len(F),'rejected by 10-minor',sum(v is not None for g in by.values()for z,v in g),'all old envelopes',len(old),'entire envelopes dead',len(reject),'old index0',0 in reject,flush=True)
  Cs.append([D,local]);
 (h/'polar_ranktwo2_tenminor.json').write_text(json.dumps(Cs,separators=(',',':'))+'\n');print('PASS geometric marked-slot transfer across',len(H),'certified actual rank-10 minors.',flush=True)
if __name__=='__main__':main()
