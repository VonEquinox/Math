from sym12_decks import *
import re,ast
def targetvol(G,j,K):
 W=P0 if j==2 else T0;pool=set(W);V=[1]+[0]*K
 while pool:
  t=min(pool);o={tuple(sorted(g[i]for i in t))for g in G};pool-=o
  if t==q:continue
  h=[g for g in G if tuple(sorted(g[i]for i in t))==t];dv=[]
  for a in(set(t),set(I)-set(t)):
   u=set(a);r=[]
   while u:
    i=min(u);s={g[i]for g in h};u-=s;r.append(len(s))
   dv.append(reduce(gcd,r))
  m=lcm(*dv);ex=(-13)%m;w=len(o);r=V;V=[0]*(K+1)
  for i,a in enumerate(r):
   for k in range(ex,(K-i)//w+1,m):V[i+k*w]+=a
 return V[-1]
data=json.loads((p.parent/'k13m32/all.json').read_text());jobs=[];template=(p/'h8-aut-margin6.log').read_text().splitlines()
for l in template:
 if not l.startswith('integer native group marginals order 6 '):continue
 G=ast.literal_eval(l.split('group key ')[1].split(' live')[0]);C=ro([GG[i]for i in G]);idxs=ast.literal_eval(l.split(' live ')[1]);
 for id,Ds in idxs:
  _,a,b,c,e,P,T,h,_,_,_,_=data[id];px=targetvol([GG[g]for g in G],2,P);tt=targetvol([GG[g]for g in G],3,T);rar=Ncfg(C[0],a)*Ncfg(C[1],b)*Ncfg(C[2],c)*Ncfg(C[4],e);
  for d in Ds:
   vol=Ncfg(C[3],d);jobs.append([list(G),id,d,P,T,a,b,c,e,px,tt,rar,vol,px*tt*rar*vol])
print('sorted raw group6 jobs',len(jobs));counter=Counter()
for row in jobs:
 k=tuple(row[0]);counter[k]+=int(row[13]<=2_000_000)
print('under2M raw',counter,'max target arrays',max(q[9]*q[10]for q in jobs));(p/'group6_deck_jobs.json').write_text(json.dumps(sorted(jobs,key=lambda q:q[-1]),separators=(',',':')))

