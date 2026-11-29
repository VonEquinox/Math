"""Last width17 isolated branch: real cut 3+3 with the unique possible nontrivial new orbit consisting of one degree-three missing endpoint. Fourteen mandatory canonical heights + three distinct single-target labels consume all seventeen positions; every height serving a physical target lies on the cone edge between its true +/- canonical endpoints. Ergo all 31 facets of the fifteen-ray mother cone are valid on this ACTUAL intermediate T. They therefore admit nonnegative lifts on the eleven-simplex-coordinate cone by LP/Farkas extension, even though raw ambient 6D physical heights need not satisfy these covectors. Use the retained 14 and all 3 requisite physical S_j as columns."""
from polar_w16_family import *
import polar_w16_targets as m
def get(tag):
 i0,J,ij,X,B,F,cX,R=inputd();d=json.loads((h/'polar_cutgraph_3.json').read_text());r=0;J=[j for j,e in enumerate(d['edges'])if r in e];assert len(J)==3;Pt=[[SS[k][j]for k in ij]for j in J];W=[v for i,v in enumerate(X)if i!=r]+Pt;return [[cv(v,f)for v in W]for f in F]
if __name__=='__main__':m.target16=get;m.go(17)
