from native_graph_k5_rank4_section import *
from refined_cnf import best_fooling,encode
import sys
Q0={i:(h,b)for i,h,b,c in res};Y=[]
for i,row in enumerate(S):
 if i in H:continue
 if i in Q0:hh,b=Q0[i];q=[sub(v,mul(b,z))for v,z in zip(row,S[hh])]
 else:q=row
 Y.append(q)
assert matrix_rank(Y)==4;G=best_fooling(Y,1);print('rank4 unique case true fool',G,flush=True);encode(Y,int(sys.argv[1]),sys.argv[2],G,True,True,False)
