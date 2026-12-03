"""Exact finite arithmetic of §142–143. Coordinates ordered X,Y,Z,S,V,H. Hasse linear coefficient matrices modulo 4."""
from itertools import combinations,product
from collections import Counter
def f2(v,j):return sum(v[i]*v[k] for i,k in combinations(set(range(6))-{j},2))%4
def solve(c,k,j):
    a,b=f2(c,1),f2(c,3);d,e=f2(k,1),f2(k,3);g,h=-f2(c,j),-f2(k,j);u=pow((a*e-b*d)%4,-1,4)
    return u*(e*g-b*h)%4,u*(a*h-d*g)%4
def cross(c,k):
    b,p=solve(c,k,4);d,q=solve(c,k,5);v=[0,b,0,p,1,0];w=[0,d,0,q,0,1]
    def cup(s):return sum((sum(s)-s[i]-s[j])*(v[i]*w[j]+v[j]*w[i]) for i,j in combinations(range(6),2))%4
    return cup(c),cup(k)
freq=Counter()
for m,kk,ll,nn,hh in product([1,3],[0,2],[1,3],[0,2],[0,2]):
    C=[1,m,0,2,2,0];K=[0,kk,1,ll,nn,hh];v=cross(C,K)[0];assert v==m-1;freq[m,v]+=1
print('three equal lower: 32 slope residues',sorted(freq.items()))
for al,be in product([0,1],repeat=2):
    C=[1,(-1-2*al)%4,0,2*al,2*al,0];K=[0,2*be,1,(-1-2*be)%4,2*be,0];sol=cross(C,K);assert sol==(0,0)
print('four equal upper, two different raw pairs: all four slope types, both mixed coefficients 0 mod 4.')
freq=Counter()
for m,kk,ll,nn,hh in product([1,3],[0,2],[1,3],[0,2],[0,2]):
    C=[1,m,0,0,0,0];K=[0,kk,1,ll,nn,hh];v=cross(C,K)[0];assert v==(m+1)%4;freq[m,v]+=1
print('two equal intermediate, lower quarter/half: 32 slope residues',sorted(freq.items()))
