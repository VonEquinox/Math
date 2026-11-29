from verify_ten_seven_all_roles import alt
from ten_seven_role_quota import *
from nine_five_overlap_integer import solve
from itertools import combinations
import subprocess
def go():
 Q=json.loads((h/'ten_seven_box_all.json').read_text());fd=h/'nine_five_overlap_quota';ct=Counter()
 for i,(k,ss)in enumerate((t for t in Q.items()if t[1][0]=='open')):
  kt=list(map(int,k.split()));D=tuple(kt[:4]);P=list(zip(kt[4::2],kt[5::2]));C=tuple(sorted(kt));V=alt(C);R=alt(D);H1=sum(1<<j for j,t in P);H2=sum(1<<t for j,t in P);old4=sum(1<<j for j in D);allh=H1|H2;H=[(1<<j)|(1<<t)for j,t in P]
  for r in range(3):
   a,b=[j for j in range(3)if j!=r];m0=[(R,H1,H2|old4,1),(R,H2,H1|old4,1),(V,H[a]|H[b],H[r],1),(V,H[a],allh^H[a],1),(V,H[b],allh^H[b],1),(V,H[r],allh^H[r],2),(V,0,allh,4)];f=fd/(k.replace(' ','_')+'_'+str(r)+'.json');v=json.loads(f.read_text());st=v['status'];w=[(E[i],F(q))for i,q in v['w']];q=lcm(*(t.denominator for c,t in w));w=[(e,int(q*t))for e,t in w];u=[]
   for Z,m,drop,nn in m0:
    y=[sum(t for (i,j),t in w if rr>>i&1 and c>>j&1 and not(drop>>j&1))for rr,c in Z if c&m==m and c&~drop];u.append(nn*max(y)if y else None)
   if st=='strict':assert sum(t for e,t in w)>sum(u)
   if st=='none':assert None in u
   ct[st]+=1
  if i%40==0:print('genuine shared original label independent Galois closures',i,ct,flush=True)
 assert ct=={'strict':951,'none':16,'open':5};print('PASS all 972 common-source candidate menus in opposite order',ct,flush=True)
 if '--integer'in sys.argv:
  for f in fd.glob('*.json'):
   if json.loads(f.read_text())['status']=='open':assert solve(f,True)==20
  print('PASS all five residuals excluded by independently verified direct integer-role menus. No five-height K23 with an overlapping original slot.',flush=True)
if __name__=='__main__':go()
