"""Try weak nine-exception cases. A timeout, a weak dual or an admissible cover is never claimed as a realization or exclusion."""
import json,sys
from gamma_dd_weak import go,here,F
from pathlib import Path
from collections import Counter
def batch():
 previous=here/'gamma9_cover_progress.txt';seen=set()
 if previous.exists():seen={l.split()[0]for l in previous.read_text().splitlines()if l.strip()and l.split()[1]in('NONE','SUPPORT')}
 data=[]
 for f in (here/'gamma9_dd_certificates').glob('*.json'):
  if f.stem in seen:continue
  try:q=F(json.loads(f.read_text())['q'])
  except (ValueError,OSError):continue
  if 10<q<=11:data.append((q,f.stem))
 t=int(sys.argv[1])if len(sys.argv)>1 else 6
 for q,n in sorted(data,reverse=True):
  try:out=go(9,list(map(int,n.split('_'))),t,True)
  except AssertionError as e:out='NEEDS_SMALL_WEIGHTS'
  with previous.open('a')as f:print(n,out,file=f)
if __name__=='__main__':batch()
