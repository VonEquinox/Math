"""All physical projective cubes plus arbitrary extra two target vertices. The unobstructed geometry is allowed; exclusions require exact all-original slack capacity."""
from anchored_cube_ten_audit import *
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
def run(k=0,total=1):
 h=Path(__file__).parent;cu={tuple(sorted(map(int,l.split()[2:10])))for l in(h/'cube_diameter_examples.dat').read_text().splitlines()};assert len(cu)==75
 U=set(range(30));Ds={tuple(sorted(t+b))for t in cu for b in combinations(sorted(U-set(t)),2)};N=len(Ds);St=[];S,B,A,K=info()
 while Ds:
  d=min(Ds);o={tuple(sorted(g[32+j]for j in d))for g in G};assert o<=Ds;Ds-=o;b=len(ref([K[j]for j in d])[0]);col=any(len(ref([K[j]for j in d if j!=t])[0])<b for t in d);St.append((d,len(o),col))
 V=[(d,z)for d,z,col in St if not col];print('75 physical cubes, arbitrary two extras, complete physical ten-sets',N,'target orbits',len(St),'cyclic',len(V),'cyclic physical',sum(z for d,z in V),flush=True)
 out=Counter()
 for i,(d,orb)in enumerate(V):
  if i%total!=k:continue
  key='_'.join(map(str,d));file=h/'gamma10_dd_certificates'/(key+'.json');Y,num,_=catalog(d,'/tmp/ico_gam_dd_rank')
  if file.exists():
   X=json.loads(file.read_text());q=audit(Y,[(a,Q(b))for a,b in X['w']]);assert q==Q(X['q'])and X['rays']==num and X['rects']==len(Y)
  else:
   w=weights(d,Y);q=audit(Y,w);file.write_text(json.dumps({'q':str(q),'rays':num,'rects':len(Y),'w':[(v,str(y))for v,y in w]},separators=(',',':'))+'\n')
  st='WEIGHT'if q>11 else integer(10,list(d),2500000,True)if q>10 else 'OPEN'
  out[st]+=1;print('case',i,key,'size',orb,'demand>',int(q),'outcome',st,flush=True)
 print('END',k,total,dict(out),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
