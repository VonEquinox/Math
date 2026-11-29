"""Isolated exact replay of the tenth target orbit, avoiding any long general D4 DFS."""
from verify_polar_four_trees import *
from polar_coplanar_four_cones import D
def main():
 d=D1;P=prlist(d);rr=json.loads((h/'polar_four_tree_0_2_8_12.json').read_text())['profiles'];_,_,M,U=pre([]);ii=ref(list(zip(*U)))[0];B=[U[i]for i in ii];os.environ['ICO_JOINT_DD']='/tmp/ico_joint_rank_d4';nt=0
 for a in rr:
  pr=P[a['p']];assert len(pr)==5 and max(sum(t>>j&1 for t in pr)for j in d)<=2;assert sig(tree.calc(d,a['p'],pr,B))==sig(a);nt+=1
 assert nt==5;Y,N=dd(d,'/tmp/ico_polar_dd');assert (Y,N)==dd(d,'/tmp/ico_polar_rank_d4');a,b=audited(d,rr,5,Y);assert(a,b)==(108,14);print('PASS final sixty alternative coplanar placements, independently over both Γ_D and joint-height DD backends, five local profiles. Together with the nine preceding independent exact checks this closes all 495 physical placements.',flush=True)
if __name__=='__main__':main()
