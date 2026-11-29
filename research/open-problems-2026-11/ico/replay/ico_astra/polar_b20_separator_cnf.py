"""For each missing canonical vertex one actual T facet must strictly separate it. Use a distinct possible nonnegative lifted Q row with a choice of all algebraically possible sign menus; do not impose a preselected facet supporting hyperplane, exact variable values, or genericity."""
from polar_b20_true_moving_endpoints import *
from polar_b20_separating_faces import research
import json
def use(k,r,secs,orient,full,rep):
 a,X=payload(k,r);path=h/f'polar_b20_sep_{k}_{r}.json';q=json.loads(path.read_text())if path.exists()else research(k,r);seps=q['menus'];n=q['physical'];assert n==40-a
 cols=[*range(a),*(ax for ax,j in X),*(j for ax,j in X)];assert len(cols)==n==len(set(cols))
 src=enc(a,X,full,orient,True);pos=src.index(" print('vars clauses shape")
 code=""" # Lift each ACTUAL T-separating facet row by Farkas. The weak finite menu for the moving row lists only forced actual zeros/positives, admittance is not geometric realization.
 for g,menu in sorted(SMAP.items()):
  marks=[V('sepdatum',g,j)for j in range(len(SCOL))]
  for j,col in enumerate(SCOL):
   prod=[]
   for l in lab:
    a1,b1,t=V('sepu',g,l),V('b',col,l),V('sepcell',g,j,l);add(-t,a1);add(-t,b1);add(-a1,-b1,t);prod.append(t);add(-t,marks[j])
   add(-marks[j],*prod)
  choices=[]
  for i,(zm,pm,_,_)in enumerate(menu):
   opt=V('sepchoice',g,i);choices.append(opt)
   for j,tt in enumerate(marks):
    if zm>>j&1:add(-opt,-tt)
    if pm>>j&1:add(-opt,tt)
  add(*choices)
"""
 src=src[:pos]+code+src[pos:];ctx=dict(vars(base),Ttrue=set(range(a))|{ax for ax,j in X},LATENT=X,FULL=full,permutations=permutations,SMAP=seps,SCOL=cols);aux={};exec(src,ctx,aux);HP.encode=aux['encode'];B=intrinsic(k,r);HP.get=lambda _:B;HP.run(1,secs,rep,k,r,f'polar_b20_sep_cnf_{k}_{r}_{orient}_{full}')
if __name__=='__main__':use(*map(int,sys.argv[1:6]),'--replay'in sys.argv)
