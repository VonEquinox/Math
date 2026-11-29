from pent10_gamma_puncture import *
import time
D=O/'mass';P=O/'gamma_protected6';P.mkdir(exist_ok=True)
def main(k,batch):
 L=[tuple(map(int,l.split()))for l in(D/'n6.dat').open()];f=D/f'result_n6_{k}of2.log';done=0;todo={int(t[1])for l in f.open()if(t:=l.split())and t[0]=='OPEN'}
 ix={d:i for i,d in enumerate(L)};special=D/'extreme_todo.dat';priority=[ix[tuple(map(int,l.split()[1:]))]for l in special.read_text().splitlines()]if special.exists()else[];todo2=[i for i in priority if i%2==k]+sorted(todo);pre=set()
 for i in todo2:
  if i in pre:continue
  pre.add(i)
  d=L[i];p=P/('_'.join(map(str,d))+'.json')
  if p.exists():continue
  q=cert(d,p);print('PROTECTED_EXACT',i,float(q),'BOUND'if q>10 else'WEAK',flush=True);done+=1
  if done>=batch:return
 print('caught current input',len(todo),'new',done,flush=True);time.sleep(3)
if __name__=='__main__':main(*map(int,sys.argv[1:]))
