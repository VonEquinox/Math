from native_graph_k5_rank4_section import *
import itertools
Q0={i:(h,b)for i,h,b,c in res};Y=[]
for i,row in enumerate(S):
 if i in H:continue
 if i in Q0:hh,b=Q0[i];q=[sub(v,mul(b,z))for v,z in zip(row,S[hh])]
 else:q=row
 Y.append(q)
P=list(zip(*Y));nm=lambda r:tuple(div(z,next(v for v in r if v!=O))for z in r);P=list(map(nm,P));print('unique projective columns',len(set(P)),[[X['columns'][j]for j,r in enumerate(P)if r==z]for z in dict.fromkeys(P)if P.count(z)>1]);R=list(map(nm,Y));print('projective rows',len(set(R)),[len([j for j,u in enumerate(R)if u==r])for r in dict.fromkeys(R)]);Z=[set(j for j,u in enumerate(q)if u==O)for q in Y];FF=[set(s)for s in json.load((p.parent/'ico_mining/ico_exact.json').open())['facets']];print('actual P facets represented',[(i,len(z))for i,z in enumerate(Z)if {X['columns'][j]for j in z}in FF]);print('physical masks row data',[(len(z),z)for z in Z])
