from nine36_joint_status_ledger import collect,T
from pathlib import Path
import json
from collections import Counter
x=Path(__file__).resolve().parent;D={int(q[0]):int(q[6])for l in(x/'nine_allpure/byN/n36.dat').open()if(q:=l.split())};U=set(json.load((T/'pending36_final.json').open()));r,closed=collect();J={i:rr for i,rr in r.items()if i in U and rr};print('U',len(U),len(J),'status 13/12 actual maximum still live',Counter((D[i],max(m.bit_count()for m in rr))for i,rr in J.items()),flush=True);print('full 13 source IDs',*[i for i,r in J.items()if D[i]==13 and 8191 in r],flush=True)
