"""Strict scope replay for ICOSI_FOLD_AUDIT.md. Run with python -B, no -O."""
from collections import Counter
from pathlib import Path
from reflection_search import action, Gtab, search
from residual_rrcb_fast import *
from verify_upper_12 import fold_chain, main as upper, SL
from verify_rrcb_ico_dual import verify
H=Path(__file__).parent

def replay():
 if not __debug__:raise RuntimeError('run assertions enabled')
 original=json.loads((H/'ico_exact.json').read_text())['S']
 fresh=list(v[2] for v in build()[1].values())
 assert [[list(x) for x in row] for row in fresh]==original
 upper()
 rows,cols,_=fold_chain((0,1,2))
 good=[(i, j) for i,j in zip(sorted(set(rows))[:6],(3,28,5,27,29,1))]
 for i,j in good: assert sign(SL[i][j])>0
 for (i,j),(k,l) in combinations(good,2):assert mul(SL[i][l],SL[k][j])==O
 print('six-cell fooling set PASS')
 search(cap=11)
 allstates=json.loads((H/'reflection_fringe.json').read_text())['all']
 assert Counter(d for d,_,_ in allstates)=={0:1,2:1,4:4,5:2,6:16,7:14,8:55,9:47,10:69,11:48}
 closed4={(53675787,541685),(118167311,1594837)}
 contain=(252645151,35420629)
 needed=(121308943,68703189)
 U,V=contain
 p,q=118167311,1594837
 assert any((action(a,p)&U)==action(a,p) and (action(b,q)&V)==action(b,q) for a,b in Gtab)
 n_closed=Counter()
 n_nodes=Counter()
 for d,B,C in allstates:
  S=[[tuple(original[i][j]) for j in range(30) if C>>j&1] for i in range(32) if B>>i&1]
  if d>=8:
   assert d+matrix_rank(S)>11
  elif 5<=d<=7 or (d==4 and (B,C) in closed4):
   rect=rects(S)
   one,two=constraints(S,rect)
   ans,num,_=fast(one,two,11-d,180.)
   if ans!='UNSAT':raise RuntimeError(f'refined covering verification did not finish: {d} {B} {C} {ans}')
   n_nodes[d]+=num
  elif d==4 and (B,C)==contain: pass
  elif d==4 and (B,C)==needed: verify(H/'rrcb_cost4_weights.json')
  elif d in (0,2):continue
  else:raise AssertionError((d,B,C))
  n_closed[d]+=1
 assert n_closed=={4:4,5:2,6:16,7:14,8:55,9:47,10:69,11:48}
 print('audited closed states:',dict(sorted(n_closed.items())), 'beyond exact upper control: not global')
 print('exact refined-cover recursion nodes:',dict(sorted(n_nodes.items())))
if __name__=='__main__':replay()
