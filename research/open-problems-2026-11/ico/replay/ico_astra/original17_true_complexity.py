"""Does the sharp 4D 17-vertex section itself admit eleven facets in an extended formulation? If yes, one composes its factorization with the checked 17-source lift of the regular target. If a lower bound is obtained, exclude only this concrete intermediate polytope."""
from polar_b17_last_joint import h
from fractions import Fraction as F
import json,sys
if __name__=='__main__':
 from polar_b17_last_joint import run
 import polar_b17_last_joint as hp
 raw=json.loads((h/'original_17_vertices_witness.json').read_text());sv=[[tuple(F(a)for a in t)for t in u]for u in raw['source_columns']];B=list(map(list,zip(*sv)));assert len(B)==32 and len(B[0])==17
 hp.get=lambda _:B;hp.run(1,int(sys.argv[1])if len(sys.argv)>1 else 1000,'--replay'in sys.argv,0,0,'original17_true_complexity')
