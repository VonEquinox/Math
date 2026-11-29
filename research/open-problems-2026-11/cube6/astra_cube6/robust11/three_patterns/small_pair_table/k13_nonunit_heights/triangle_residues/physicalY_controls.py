from pathlib import Path
import re,json,subprocess,sys
from itertools import combinations
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));d={s:i for i,s in enumerate(T)};W=(p/'frame-from-5.res').read_text().splitlines()[0].split()[5:]
for v in [3,4,5,6]:
 a=[tuple(map(int,l.split()))for l in(p/f'plant{v}.native').read_text().splitlines()];_,k,h,*n=(p/f'plant{v}.jobs').read_text().split();k=int(k);Y=[0]*35;E=[0]*35;D=[0]*35
 for row in a:
  b=tuple(sorted((1-i for i in row if i!=1),reverse=True));t=tuple(i for i,x in enumerate(row)if x<=0)
  if b==(2,1,1,1):Y[d[tuple(i for i,x in enumerate(row)if x==0)]]+=1
  if b==(2,2,1):E[d[t]]+=1
  if b==(3,1,1):D[d[t]]+=1
 w=[sum(sum(c[i]for i in q)==1 for c in a)-k+E[j]+D[j]for j,q in enumerate(T)];F=[x-3*e for x,e in zip(w,E)];S=(sum(F)+3*sum(Y))//5;assert 5*S==sum(F)+3*sum(Y)
 for i in range(7):assert (sum(Y[j]for j,u in enumerate(T)if i in u)-sum(F[j]for j,u in enumerate(T)if i in u)-S)%2==0
 print('true isolated price/221-to-Y projected degree parity pass',k,h,sum(Y),sum(w))
