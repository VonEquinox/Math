from native_graph_lift_rectangle import *
from refined_cnf import encode
from fractions import Fraction as F
from math import lcm
import sys
def gen(m,out=None,reverse=False):
 a,se,S=exact_matrix(m);assert len(se)==30
 ix=[i for i,s in enumerate(S)if any(v!=(0,0)for v in s)];c=list(range(30))
 if reverse:ix=ix[::-1];c=c[::-1]
 Y=[[S[i][j]for j in c]for i in ix];rs=a.rank();r=matrix_rank(Y);A=best_fooling(Y,2.0);print('actual all-fixed native coefficient matrix',len(Y),'x',len(c),'rank',r,'Gamma rank',rs,'anchor',len(A),flush=True);(T/f'forced{m}_{int(reverse)}.json').write_text(json.dumps({'m':m,'S':Y,'A':A,'rows':ix,'columns':c},separators=(',',':')))
 if out:encode(Y,11,out,A,True,True,False)
if __name__=='__main__':gen(int(sys.argv[1]),sys.argv[2]if len(sys.argv)>2 else None,len(sys.argv)>3)
