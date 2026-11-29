"""Integer relaxation of actual simultaneous contracted geometry. Unknown original system arbitrary: only its individual plane counts per automorphism orbit are projected. Search tree certified with integer prices. Positive is NOT original-system feasibility."""
from pathlib import Path
import sys,json,time,numpy as np
from seven19_high_quotient_light import Geo
from seven19_orbit_integer import solve
from seven19_orbit_proof import test
def make(z,pr):
 a=np.load(z);G=Geo.__new__(Geo);G.t=t=int(a['t']);G.F=F=a['F'];G.D=D=a['D'];u=a['up'].copy()
 for h in json.load(open(pr))['proof']:
  y=np.zeros(len(D),dtype=np.int64)
  for j,c in h:y[j]=c
  u=G.proof(y,u);assert u is not None
 idx=np.flatnonzero(u);uu=u[idx];F=np.c_[F[:,idx].T,-np.eye(len(idx),dtype=int)[:,uu<t]];D=np.r_[D,-uu[uu<t]];return dict(target=D.tolist(),layers=[],options={'0':F.tolist()},profiles=[([],[(0,t)])]),idx
if __name__=='__main__':
 J,ix=make(*sys.argv[1:3]);print('group integer rows/columns',len(J['target']),len(ix),flush=True);f=Path(sys.argv[3]);z=solve(J,0,time.monotonic()+float(sys.argv[4]));f.write_text(json.dumps(z,separators=(',',':')));print(z['st'],z.get('nodes'),test(J,0,z['tree'])if z['st']=='NO'else '',flush=True)
