"""Five rank-two local blocks in an overall rank-two polar residual: all true selected supports lie on the common kernel line, every occupied slot is in Γ0; other failed blocks may exist, so use only UNRESTRICTED support rectangles on the six outside labels."""
from polar_rankone_four_line import *
from polar_rankone_five_bands import bands,catalog
from positive_orbits import orbs
from aggregate_orbits import dual,RFILE
from scipy.optimize import linprog
import json
D0=(0,2,4,6)
def forced():
 from pathlib import Path
 s=json.loads(Path('polar_coplanar_last_value.json').read_text());E0=set(map(tuple,s['E']));P=[]
 for a in [8,16]:P.append((f'k22a{a}',{(i,j)for i,j in E0 if j!=a}))
 D=(0,2,4,6,8);pr=catalog()[25];_,_,M,V=pre([]);L,U,called,nv,s=bands(pr,M,V);E=set()
 for j in set(range(32))-set(D):
  z=sum(1<<i for i in range(30)if S[i][j]==O);caps=[]
  for l in range(len(pr)):
   if z&called[l]:caps.append(O);continue
   m=[div(S[i][j],L[l][i])for i in range(30)if L[l][i]!=O];caps.append(min(m,key=keyq)if m else None)
  for i in range(30):
   u=S[i][j];ss=sumq(min(u,mul(U[l][i],m),key=keyq)if m is not None else(O if U[l][i]==O else u)for l,m in enumerate(caps))
   if sign(sub(u,ss))>0:E.add((i,j))
 assert len(E)==605;P.append(('k23',E));return P
def main():
 import subprocess
 from pathlib import Path
 P=forced();X=np.load(RFILE)['counts'].astype(np.int64);X=np.unique(X,axis=0)
 for tag,E in P:
  Osets=[set((i,j)for j,i in qq)&E for f,v,qq in orbs];d=np.array(list(map(len,Osets)),dtype=np.int64);oo,cap,w=dual(X,d);print(tag,'all geometry-free uniform',oo,cap,oo/cap,'E',len(E),flush=True); masks=[[sum(1<<i for i,k in os if k==j)for os in Osets]for j in range(32)];ff=Path('/tmp/ico_'+tag+'_scope_10.dat');ff.write_text(' '.join(str(t)for z in masks for t in z));out=Path('/tmp/ico_'+tag+'_counts_10.dat');p=subprocess.run(['/tmp/ico_polar_raw_scope',ff,'../ico_mining/ico_rects.json',out],capture_output=True,text=True,check=True);print(p.stdout.strip(),flush=True)
  cc=np.loadtxt(out,dtype=np.int16);oo,cap,w=dual(cc,d);print(tag,'integer-certified actual residual cells vs ALL 1,509,714 support rectangles:',oo,cap,oo/cap,'strict for 6?',oo>6*cap,'w',w,'sizes',d.tolist(),flush=True)
  import json
  Path('polar_ranktwo5_'+tag+'.json').write_text(json.dumps({'E':sorted(E),'d':d.tolist(),'w':w,'total':oo,'cap':cap},separators=(',',':'))+'\n')
if __name__=='__main__':main()
