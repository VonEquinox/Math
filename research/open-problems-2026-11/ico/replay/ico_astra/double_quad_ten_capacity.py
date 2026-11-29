from anchored_cube_ten_audit import *
from collections import Counter
def main(k,n):
 h=Path(__file__).resolve().parent;stats=Counter()
 for l in(h/'double_quad_ten_orbits.dat').read_text().splitlines():
  i,orb,p,*d=map(int,l.split())
  if i%n!=k:continue
  key='_'.join(map(str,d));f=h/'gamma10_dd_certificates'/(key+'.json');Y,r,_=catalog(d,'/tmp/ico_gam_dd_rank')
  if f.exists():X=json.loads(f.read_text());q=audit(Y,[(c,Q(w))for c,w in X['w']]);assert q==Q(X['q'])and X['rays']==r and X['rects']==len(Y)
  else:w=weights(d,Y);q=audit(Y,w);f.write_text(json.dumps({'q':str(q),'rays':r,'rects':len(Y),'w':[(c,str(v))for c,v in w]},separators=(',',':'))+'\n')
  tag='WEIGHT'if q>11 else integer(10,d,2000000,True)if q>10 else 'OPEN';stats[p,tag]+=1;print('case',i,key,'size',orb,'double-pencil',p,'result',tag,flush=True)
 print('END',k,n,'outcomes',dict(stats))
if __name__=='__main__':main(*map(int,sys.argv[1:]))
