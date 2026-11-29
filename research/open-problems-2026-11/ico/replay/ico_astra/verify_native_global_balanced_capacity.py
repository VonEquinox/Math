"""Independently reconstruct the usable calibrated rays by REVERSE exact
rank-DD, and allow only supports actually living on >=2 native columns.
Independently enumerate all coverage witnesses through a low/high split
table; exact integer bit operations. Report a support maximum, not an NMF."""
from native_global_balance_capacity import ge
from native_graph_disconnected_k2_types import *
from itertools import combinations
import os
S,X,ts=ge();eq=A;dat=' '.join(map(str,[len(eq),*(x for r in eq for x in r)]))+'\n'
raw=subprocess.run(['/tmp/ico_gam_dd_rank'],text=True,input=dat,capture_output=True,check=True).stdout.split();n,k,l,*r=map(int,raw);assert n==len(r)==54;columns=sorted(sum(1<<j for j,b in enumerate(B)if not u&b)for u in r);assert columns.count(0)==42
V=sorted(sum(1<<j for j,c in enumerate(S)if c>>i&1)for i in range(12));assert V==columns[42:];w1=[1,2,8,20,68,1072];cover=[j for j,s in enumerate(S)if __import__('functools').reduce(int.__or__,(a for a in w1 if s&a==a),0)==s];print('actual seven-column support witness',cover,[(j,[i for i,a in enumerate(w1)if a&S[j]==a])for j in cover],flush=True)
for j in cover:
 print(j,'exact primitive column',X[j],'assignment',[(a,[(i,s,t,u,v)for i,s,t,u,v in X[j]if a>>i&1])for a in w1 if S[j]&a==a],flush=True)
path=h/'native_global_balance_capacity_verify.cpp';out='/tmp/ico9sixpure/globalBalancedCapB';subprocess.run(['g++','-std=c++17','-O3','-march=native',str(path),'-o',out],check=True);subprocess.run([out,str(T/'globalBalancedCap.dat')],check=True)
