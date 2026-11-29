"""Last 3+3 cut at balanced width18. Once width17 is impossible, the only actual omitted endpoint set not previously excluded is a degree3 and the unique degree2 hole (checked by all 2^15 subsets). Thirteen remaining canonical endpoints and five single-target labels fill all eighteen places. Hence all actual balanced vertices are inside the canonical 15-ray mother cone, making all its intrinsic inequalities Farkas-valid on the real simplex slice. Compute their values on the thirteen known retained heights and the five real physical slack columns."""
from polar_w16_family import *
from polar_cutgraph_budget import budget
import polar_b17_last_joint as jrun
def get(tag):
 K=3;rm=16385;d=json.loads((h/'polar_cutgraph_3.json').read_text());N=len(d['heights']);assert N==15;E=d['edges'];J=[k for k,p in enumerate(E)if any(rm>>i&1 for i in p)];assert len(J)==5
 # For any subset of this maximal omission mask, both possible singletons were already excluded at width seventeen via mandatory matrices, not just via the cardinality lower bound. A new underlying 18-slot model can also have a previous omission mask while adding an unused vertex: those SAME old physical-column matrices apply (see polar_b17_last_joint mode zero and b16 physical degree2).
 i0,J0,ij,X,bs,F,cX,R=inputd();W=[v for k,v in enumerate(X)if not(rm>>k&1)]+[[SS[k][j]for k in ij]for j in J];return [[cv(v,f)for v in W]for f in F]
if __name__=='__main__':
 jrun.get=get;jrun.run(1,int(sys.argv[1])if len(sys.argv)>1 and sys.argv[1].isdigit()else 1200,'--replay'in sys.argv,3,16385,'polar_b18_last_intrinsic_joint')
