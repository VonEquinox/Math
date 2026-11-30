#!/usr/bin/env python3
"""Condition exact unsigned K6 two-coordinate flow on the exceptional same-plane pair."""
import argparse
from collections import Counter
from itertools import combinations
import json,hashlib,math
p=argparse.ArgumentParser();p.add_argument('K6');p.add_argument('cdim');p.add_argument('--reverse',action='store_true');a=p.parse_args()
E=[tuple(x) for x in json.load(open(a.K6))['edge']];raw=json.load(open(a.cdim));out={};hist=Counter()
def basis(L):
 parent=list(range(6));T=[];B=[]
 def find(i):
  while i!=parent[i]:i=parent[i]
  return i
 for j in L:
  n,m=map(find,E[j])
  if n==m:B.append(j)
  else:parent[n]=m;T.append(j)
 def path(i,j,available):
  if i==j:return []
  for k in available:
   x,y=E[k]
   if i not in (x,y):continue
   v=y if i==x else x
   op=path(v,j,[k0 for k0 in available if k0!=k])
   if op is not None:return [(k,1 if i==x else -1),*op]
  return None
 C=[]
 for k in B:
  i,j=E[k];op=path(j,i,T);assert op is not None
  C.append(dict([(k,1),*op]))
 A=[[v.get(k,0) for v in C] for k in L]
 for n in range(6):
  assert all(sum(((E[k][0]==n)-(E[k][1]==n))*A[i][j] for i,k in enumerate(L))==0 for j in range(len(B)))
 return A
def proj(v):
 h=math.gcd(*v)
 if not h:return None
 if next(x for x in v if x)<0:h=-h
 return tuple(x//h for x in v)
for s in ('red','blue'):
 R=[]
 for L,P in raw[s][::-1] if a.reverse else raw[s]:
  QQ=basis(L);d=len(QQ[0]);J=list(combinations(range(d),2));I=list(combinations(range(6),2))
  def k(i,j):return proj(tuple(QQ[i][u]*QQ[j][v]-QQ[j][u]*QQ[i][v] for u,v in J))
  f,g=map(L.index,P);b=k(f,g);groups=list(range(6))
  for i,j in I:
   c=k(i,j)
   if c is None or b==c:
    v,w=groups[i],groups[j]
    if v!=w:groups=[v if u==w else u for u in groups]
  n=len(set(groups))
  if n<4 or s=='blue' and groups.count(groups[f])!=2:
   hist[s+'_kill']+=1;continue
  R.append([L,P,[sorted(L[i] for i,v in enumerate(groups) if v==w) for w in sorted(set(groups))]])
  hist[s+'_live']+=1;hist[s+'_d'+str(d)]+=1
 out[s]=sorted(R)
q=json.dumps(out,separators=(',',':'))
print(json.dumps(dict(summary=hist,digest=hashlib.sha256(q.encode()).hexdigest(),data=out),separators=(',',':')))
