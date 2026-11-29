import sys,json,time
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'astra_max_plane'))
from search_other_residues import *
here=Path(__file__).parent
def run():
  from scipy.optimize import milp
  systems=[];seen=set()
  for gr,gens in groupgens():
    orow=orbit(S,gens,lambda t,g:tuple(sorted(g[i] for i in t)));ocol=orbit(B,gens,lambda b,g:tuple(b[i] for i in g));key=tuple(tuple(sorted(c)) for c in ocol)
    if key in seen:continue
    seen.add(key);rr=[o[0] for o in orow];M=np.stack([A[rr][:,c].sum(1) for c in ocol],1);s=np.array([len(c) for c in ocol]);rp=np.array([len(o)*weights[o[0]] for o in orow]);systems.append((len(ocol),M,s,rp,ocol,gr))
  groups=sorted(systems,key=lambda o:o[0]);vals={i:{'lower':(49*i+19)//20,'upper':99} for i in range(4,16)};vals[4]['lower']=11
  for nc,M,s,rp,ocol,gr in groups:
    if nc>180:continue
    for k,V in vals.items():
      for m in range(V['lower'],min(V['upper'],V['lower']+3)):
       budget=60*m-147*k;cap=m//s;keep=np.flatnonzero(cap>0)
       C=csc_matrix(np.vstack([M[:,keep],s[keep]]));low=[k]*len(rp)+[m];hi=[k+budget//q for q in rp]+[m]
       res=milp(np.zeros(len(keep)),integrality=np.ones(len(keep)),bounds=Bounds(0,cap[keep]),constraints=LinearConstraint(C,low,hi),options={'time_limit':.7,'mip_rel_gap':0.})
       if res.x is None:continue
       xx=np.zeros(len(B),int)
       for j,x in zip(keep,np.rint(res.x).astype(int)):xx[ocol[j]]=x
       assert xx.sum()==m and min(A@xx)>=k
       name=here/f'upper-{k}-{m}-weight1.json';name.write_text(json.dumps({''.join(map(str,b)):int(x) for b,x in zip(B,xx) if x}))
       print('UPPER',k,m,gr,nc,flush=True);V['upper']=m;break
    print('GROUP',gr,nc,','.join(f'{k}:{v["upper"]}' for k,v in vals.items()),flush=True)
if __name__=='__main__':run()
