#!/bin/sh
set -eu
D=$(CDPATH= cd -- "$(dirname "$0")"&&pwd)
O=$(mktemp -d)
python "$D/low_rank_00QQ_hosts.py" >"$O/hosts"
c++ -std=c++17 -O2 "$D/low_rank_00QQ_actual.cpp" -o "$O/orig"
c++ -std=c++17 -O2 "$D/low_00QQ_dark_only.cpp" -o "$O/last"
n=$(wc -l <"$O/hosts")
for j in 0 1 2 3 4 5;do
 "$O/orig" "$O/hosts" $((j*n/6)) $(((j+1)*n/6))>"$O/a.$j.log" &
done
wait
python - "$O" <<'PY'
from pathlib import Path
import sys
O=Path(sys.argv[1]);valid={}
for p in O.glob('a.*.log'):
 for z in p.read_text().splitlines():
  if z and z[0].isdigit():
   j,i,mu,r,e,ret,*_=map(int,z.split()[:6]);assert i not in valid;valid[i]=(mu,r,ret)
assert len(valid)==1382 and sum(v[0]for v in valid.values())==107823
assert sorted(i for i,(m,r,t)in valid.items()if t)==[302,303,312,330,415,416,431,709,719,760,774]
assert all(r==6 for m,r,t in valid.values()if t)
rows=[z for z in (O/'hosts').read_text().splitlines()if valid[int(z.split()[0])][2]]
assert len(rows)==11 and sum(int(z.split()[1])for z in rows)==640
(O/'left').write_text('\n'.join(rows)+'\n')
print('PASS initially left 11 orbits, 640 labels, all rank 6')
PY
for j in 0 1 2 3;do
 "$O/last" "$O/left" $((j*11/4)) $(((j+1)*11/4))>"$O/l.$j.log" &
done
wait
python - "$O" <<'PY'
from pathlib import Path
import sys
O=Path(sys.argv[1]);tot={}
for p in O.glob('l.*.log'):
 for z in p.read_text().splitlines():
  if z and z[0].isdigit():
   j,i,m,r,e,t=map(int,z.split()[:6]);assert i not in tot and t==0;tot[i]=m
assert len(tot)==11 and sum(tot.values())==640
print('PASS all 640 eliminated by true dark demands and the joint second-bit equations')
PY
