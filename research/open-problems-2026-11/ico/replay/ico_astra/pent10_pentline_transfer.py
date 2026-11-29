from pent10_gamma_puncture import *
from verify_pent10_pentline import positions
def main():
 p=O/'gamma_pentline';r=positions();W=[]
 # Coarsen candidate weights to a common exactly integral grid; none need be feasible a priori.
 for f in sorted(p.glob('*.json')):
  q=json.loads(f.read_text());w=tuple((i,round(F(x)*10**5))for i,x in q['weights']if round(F(x)*10**5));W.append(w)
 W=sorted(set(W),key=len);c=subprocess.Popen(['/tmp/ico_punc9/wtrans'],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True)
 c.stdin.write(str(len(W))+'\n')
 for w in W:c.stdin.write(' '.join(map(str,[len(w),*(a for i,x in w for a in (*E[i],x))]))+'\n')
 c.stdin.flush();y=0;n=0
 for i,d in reversed(list(enumerate(r))):
  f=p/('_'.join(map(str,d))+'.json')
  if f.exists():continue
  Y,m=catalog(d);c.stdin.write(str(len(Y))+' '+' '.join(str(z)for u in Y for z in u)+'\n');c.stdin.flush();j=int(c.stdout.readline());n+=1
  if j<0:continue
  w=W[j];q0=max(sum(x for ix,x in w if r>>E[ix][0]&z>>E[ix][1]&1)for r,z in Y);q=F(sum(x for _,x in w),q0);assert q>10
  ww=[(i,F(x,q0))for i,x in w];assert g.audit(Y,ww)==q;t=dict(weights=[(i,str(x))for i,x in ww],q=str(q),rays=m,rects=len(Y))
  if not f.exists():f.write_text(json.dumps(t,separators=(',',':'))+'\n');y+=1
  print('TRANSFER',i,'success',y,'of',n,'q',float(q),flush=True)
 c.stdin.close();assert not c.wait();print('PASS positive sparse template transfer',y,'/',n,flush=True)
if __name__=='__main__':main()
