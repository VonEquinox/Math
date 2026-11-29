from refined_cnf import *
from reflection_search import G,fs,F,vs
from construct_ico import fl
from residual_screen import div
S=load(False);P={(i,j) for i,r in enumerate(S) for j,v in enumerate(r) if v!=O};orbs=[]
while P:
 e=min(P);i,j=e;t={(g[i],g[32+j]) for g in G};assert t<=P;P-=t;k=div(S[i][j],F[fs[i]][1]);orbs.append((len(fs[i]),k,sorted(t)))
orbs.sort(key=lambda z:(fl(z[1]),z[0],tuple(z[2][0])))
if __name__=='__main__':
 for q,(f,v,orb) in enumerate(orbs):print(q,'facet-val-orbit size-ex',f,v,len(orb),orb[0]);
