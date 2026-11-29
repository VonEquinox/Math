"""Exact case-specific sparse positive cell certificates for the most important remaining physical failure sets. The proposer is integer fictitious play; only exact recalculated full rectangle maxima count. No optimizer, numpy/scipy, dense matrices or large retained RAM. Store the same rational proof format as the LP proposer."""
from pent10_mass_lowmem import catalog,h,D,A,B,F
from pathlib import Path
from fractions import Fraction
import subprocess,json,sys
E=[(i,j)for i in range(32)for j in range(30)if not(B[j]>>i&1)];keep=[p for p,e in enumerate(E)if e[0]];assert len(E)==840 and len(keep)==815;X=h/'pent10_fivefour';out=X/'gamma_game';out.mkdir(exist_ok=True)
def run(j,n,limit,plan):
 Z=[tuple(map(int,l.split()))for l in(D/plan).open()];P=subprocess.Popen(['/tmp/ico_punc9/pentgame',str(limit)],text=True,stdin=subprocess.PIPE,stdout=subprocess.PIPE);P.stdin.write(str(len(keep))+' '+' '.join(str(x)for p in keep for x in E[p])+'\n')
 for k,l in enumerate(Z):
  if k%n!=j:continue
  d=l[-6:];tag='_'.join(map(str,d));q=out/(tag+'.json')
  if q.exists()or (X/'gamma_protected6'/(tag+'.json')).exists():continue
  RR,nn=catalog(d);P.stdin.write(str(len(RR))+' '+' '.join(str(y)for r in RR for y in r)+'\n');P.stdin.flush();sx=P.stdout.readline().split();assert sx
  if sx[0]=='OPEN':print('MISS',tag,flush=True);continue
  o,mx,t,*w=map(int,sx[1:]);assert len(w)==2*t;W=[(*E[keep[i]],v)for i,v in zip(w[::2],w[1::2])];assert sum(v for _,_,v in W)==o and o>10*mx and mx==max(sum(v for i,j,v in W if r&(1<<i)and c&(1<<j))for r,c in RR)
  a={'weights':[(keep[i],str(Fraction(v,mx)))for i,v in zip(w[::2],w[1::2])],'q':str(Fraction(o,mx)),'rays':nn,'rects':len(RR)};q.write_text(json.dumps(a,separators=(',',':'))+'\n');print('PROVED',tag,o,mx,flush=True)
 P.stdin.close();assert P.wait()==0
if __name__=='__main__':run(*map(int,sys.argv[1:4]),sys.argv[4])
