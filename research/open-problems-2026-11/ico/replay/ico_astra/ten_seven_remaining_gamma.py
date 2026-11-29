"""Re-evaluate every surviving real metric five-source motif with exact original Γ polyhedral quotas. No logged timeout is an exclusion."""
from gamma_dd_census import *
import gamma_dd_weak as W
from concurrent.futures import ThreadPoolExecutor
def one(k):
 D=list(map(int,k.split('_')));out=here/'ten_seven_3g'/'gamma10_dd_certificates';out.mkdir(exist_ok=True,parents=True);f=out/(k+'.json');old=here/'gamma10_dd_certificates'/f.name;Y,n,m=catalog(D,'/tmp/ico_gam_dd_rank')
 if f.exists()or old.exists():
  z=json.loads((f if f.exists()else old).read_text());w=[(i,F(q))for i,q in z['w']];q=audit(Y,w);assert z['q']==str(q)and z['rays']==n and z['rects']==len(Y)
 else:
  w=weights(D,Y);q=audit(Y,w);z=dict(w=[(i,str(v))for i,v in w],q=str(q),rays=n,rects=len(Y))
 f.write_text(json.dumps(z,separators=(',',':'))+'\n');print('metric survivors exact quota',k,'q',q,flush=True)
 if q>11:return'strict'
 if q<=10:return'low'
 W.here=here/'ten_seven_3g';return W.go(10,D,15,rank=True)
def main():
 K=json.loads((here/'ten_seven_box_open_survivors.json').read_text());I=json.loads((here/'ten_seven_degree3_gamma_inventory.json').read_text());R=[]
 for v in K:R.append(I[v][0])
 def job(k):
  with (here/'ten_seven_3g'/('search_'+k+'.log')).open('w')as f:r=subprocess.run([sys.executable,__file__,k],stdout=f,stderr=f)
  z=(here/'ten_seven_3g'/('search_'+k+'.log')).read_text().splitlines();print('genuine metric-Γ',k,'result',z[-1],flush=True)
 (here/'ten_seven_3g').mkdir(exist_ok=True)
 with ThreadPoolExecutor(max_workers=3)as p:list(p.map(job,R))
if __name__=='__main__':
 if len(sys.argv)>1:print('result',one(sys.argv[1]),flush=True)
 else:main()
