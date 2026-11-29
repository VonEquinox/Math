from real_native_role_integer import *
from nine_five_true_three_k24 import menus
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
import sys
def run0(type0):
 fd=h/('nine_five_k24_d3_quota'if type0==0 else'nine_five_orphan_quota');stat=Counter();M=[1,1,1,1,1,2,2,2]
 for f in sorted(fd.glob('*.json')):
  if json.loads(f.read_text())['status']!='open':continue
  t=list(map(int,f.stem.split('_')));D=tuple(t[:3]);u,v=t[-2:]
  if type0==0:P=tuple(zip(t[3:11:2],t[4:11:2]));n0,n1=zip(*P)
  else:pp=tuple(zip(t[3:9:2],t[4:9:2]));o=t[9];P=(*pp,(o,));n0,n1=zip(*pp);n0=(*n0,o)
  G=menus(D,P,n0,n1,(u,v));dest=h/('nine_five_true3_drat'if type0==0 else'nine_five_orphan_drat');rep='--replay'in sys.argv
  if (dest/(f.stem+'.json')).exists()and not rep:stat['past proof']+=1;continue
  stat[run(G,M,dest,f.stem,int(sys.argv[2]),rep)]+=1
 print('PASS recorded finite typed-cover verdicts',type0,stat,flush=True)
if __name__=='__main__':run0(int(sys.argv[1]))
