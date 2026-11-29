"""\`t10_64_lone_mark_capacity.py\` with bit-packed exact union closures."""
from t10_colored_receiver import *
from native_global_balance_joint_exact import S as SS,Gp
from collections import Counter
import json,subprocess,tempfile
d=json.loads((H/'nativeGraph/globalBalancedLinearRank6Price.json').read_text())[-1]
q0=d['q'];E=[(i,j)for i in range(12)for j in range(30)if SS[j]>>i&1]
J=[j for (i,j),a in zip(E,d['w'])if a==10000000]
assert len(set(J))==len(J)==16
L=sorted({tuple(sorted(c[j]for j in J))for c,r in Gp if all(q0[r[i]]==q0[i]for i in range(12))or all(q0[r[i]]==-q0[i]for i in range(12))})
B=[sum(1<<j for j,a in enumerate(A)if a[i])for i in range(32)]
print('same functional sign physical primitive witnesses',len(L),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_lone64_')as tmp:
 f=Path(tmp)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_64_lone_mark_opt.cpp','-o',f],check=True)
 data=[len(L),*raw,*B,*(x for r in L for x in r)]
 o=subprocess.run([f],input=' '.join(map(str,data))+'\n',capture_output=True,text=True,check=True).stdout.splitlines()
 out=[]
 for t in o:
  if t.startswith('remaining'):print(t,flush=True);continue
  out.append(list(map(int,t.split())))
 print('exact necessary lone source supports by maximum failure capacity',dict(Counter(p.bit_count()for m,p in out)),flush=True)
 (P/'t10_64_lone_mark_footprints_opt.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
