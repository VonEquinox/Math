#!/usr/bin/env python3
"""Reproduce the proposed short-orbit parity correction directly on every labeled cut (no character formula assumed in the test)."""
from itertools import product,permutations
from math import prod,lcm
from fractions import Fraction as F
def ab(ds):
 elems=list(product(*(range(d)for d in ds)));return elems,lambda u,v:tuple((x+y)%d for x,y,d in zip(u,v,ds))
def di(t):return list(product(range(t),range(2))),lambda u,v:((u[0]+(-1)**u[1]*v[0])%t,(u[1]+v[1])%2)
def sym(t,alt=False):
 def invs(z):return sum(z[j]>z[k]for j in range(t)for k in range(j+1,t))
 P=[p for p in permutations(range(t))if not alt or invs(p)%2==0];return P,lambda u,v:tuple(u[x]for x in v)
def quat():
 # Q8 elements {-1,1}*{1,i,j,k}; sign 0 positive.
 return list(product(range(4),range(2))),lambda u,v:(u[0]^v[0],(u[1]+v[1]+int(u[0]>0 and v[0]>0 and (u[0]==v[0]or (u[0],v[0])in [(2,1),(3,2),(1,3)])))%2)
def run(name,grp):
 V,mul=grp;N=len(V);idx={x:i for i,x in enumerate(V)};tab=[[idx[mul(x,y)]for y in V]for x in V];I=next(j for j,r in enumerate(tab)if r==list(range(N)));inv=[next(j for j,z in enumerate(r)if z==I)for r in tab];conj=lambda g,h:tab[tab[g][h]][inv[g]]
 assert all(tab[tab[x][y]][z]==tab[x][tab[y][z]]for x in range(N)for y in range(N)for z in range(N))
 invol={x for x in range(N)if x!=I and tab[x][x]==I};cls=[]
 while invol:
  h=min(invol);C={conj(g,h)for g in range(N)};invol-=C;cls.append((h,C))
 ord4=[x for x in range(N)if tab[x][x]!=I and tab[tab[x][x]][tab[x][x]]==I];O=[tab[ord4[0]][ord4[0]]]if ord4 else [h for h,C in cls];assert len(O)%2
 # Real edge sets from group multiplication; compute all label cuts and their K_P, enforcing correction hit divisibility directly.
 edges=[[((1<<g)|(1<<tab[g][h])) for g in range(N)if g<tab[g][h]]for h in O]; assert all(len(o)==N//2 for o in edges)
 alls=(1<<N)-1; images=[]
 for p in tab:
  im=[0]*(1<<N)
  for S in range(1,1<<N):i=(S&-S).bit_length()-1;im[S]=im[S^(1<<i)]|(1<<p[i])
  images.append(im)
 for S in range(1,1<<(N-1)):
  K=sum(im[S]in(S,alls^S)for im in images);e=sum((S&f).bit_count()==1 for o in edges for f in o);assert e%K==0,(name,S,K,e)
 print(name,N,'selected',len(O),'pair-orbits; direct marked checks',2**(N-1)-1)
if __name__=='__main__':
 for name,data in [('C4',ab([4])),('V4',ab([2,2])),('C8',ab([8])),('C4x2',ab([4,2])),('E8',ab([2,2,2])),('D8',di(4)),('Q8',quat()),('C12',ab([12])),('A4',sym(4,True)),('D12',di(6)),('E8x2',ab([2,2,2,2]))]:run(name,data)
