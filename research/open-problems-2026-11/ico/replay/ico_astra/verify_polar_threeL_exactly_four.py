"""Under the polar 6D eleven-source, intrinsic-rank-two, exactly-three-real-common-line-slot hypothesis, prove that precisely four pentavalent physical local blocks fail. Optional --full replays the balanced T width18 and one-full-block prerequisites."""
from verify_polar_rankone_six import run,h
from polar_dd_audit import dd
from polar_rankone_four_line import S
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import os,sys,json
def main():
 if '--full'in sys.argv:
  run([sys.executable,'verify_polar_b17_cut_rigidity.py']);run([sys.executable,'verify_polar_ranktwo_one_full.py'])
 run([sys.executable,'polar_ranktwo_mixed_census.py']);run([sys.executable,'polar_r2_three_line_cores.py',6,5]);run([sys.executable,'polar_r2_three_line_concurrence.py'])
 z=json.loads((h/'polar_r2_3line_cores5.json').read_text());q=[(K[-1],i,P)for K,n,t,ps in z for i,(P,s)in enumerate(ps)];assert [(x,i)for x,i,p in q]==[(8,0),(8,1),(8,2),(8,3),(16,0),(16,1)]and sum(row[1]*row[2].get('pass',0)for row in z)==360 and sum(row[1]*row[2]['raw']for row in z)==118800
 run(['g++','-O3','-std=c++17','golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_r23_joint_rank']);run(['g++','-O3','-std=c++17','polar_gamma_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_r23_gamma_rank'])
 for K in[(0,2,4,6,8),(0,2,4,6,16)]:
  y,n=dd(K,'/tmp/ico_r23_gamma_rank');t,n1=dd(K,'/tmp/ico_polar_dd');assert n==n1 and t==y;print('PASS all allowed exterior partial-balance traces (independent rank-on-zero-face facet-adjacency oracle)',K,'rays',n,'rectangles',len(y),flush=True)
 os.environ['ICO_JOINT_DD']='/tmp/ico_r23_joint_rank'
 case=[[sys.executable,'polar_r2_three_line_five_coarse.py','--replay']]+[[sys.executable,'polar_r2_3line_five_fastsplit.py',a,b,'--replay']for a,b in[(8,2),(8,3),(16,1)]]
 with ThreadPoolExecutor(max_workers=4)as p:list(p.map(run,case))
 run([sys.executable,'polar_r2_three_line_cores.py',4]);
 with ThreadPoolExecutor(max_workers=2)as p:list(p.map(run,[[sys.executable,'polar_r2_3line_five_fastsplit.py',0,b,'--replay']for b in (0,1)]))
 print('PASS all four-target marked choices must use all three real and both virtual core slots; 9+784 sets cannot be filled by five outside components.',flush=True)
 print('PASS all five/six-failure 3-real-common-L polar total-rank-two cases excluded. Hence EXACTLY FOUR truly failed blocks in this conditional model. Does not rule out three real L slots or unrestricted width eleven.',flush=True)
if __name__=='__main__':main()
