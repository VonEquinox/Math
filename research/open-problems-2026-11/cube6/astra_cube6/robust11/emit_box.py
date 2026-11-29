"""Serialize all true sheets in every shape and either all admissible or only LP-open queries."""
from near_dual import *
m=int(sys.argv[1]);selected=sys.argv[2];out=open(sys.argv[3],'w');print(len(groups),file=out)
for i,(w,d,a,z,A)in enumerate(groups):
 ms=[sum(int(e)<<j for j,e in enumerate(c))for c in A];print(i,d,*a,len(ms),*ms,file=out)
pfs=profile(m);gs=graphreps(m)
if selected=='ALL':
 rows=[]
 for i,(f,G)in enumerate(gs):
  for k,(z,sel,lw)in enumerate(pfs):
   for a,b,o in patterns(G):
    dd=np.bincount(lev[[a,b]],minlength=3)
    if np.any(dd+z<0)or lw>3+weight[a]+weight[b]:continue
    rows.append((i,k,V[a],V[b]))
else: rows=[tuple(map(int,l.split()))for l in Path(selected).read_text().splitlines()]
print(len(rows),file=out)
for i,k,u,v in rows:
 f,G=gs[i];z,sel,lw=pfs[k];print(i,k,m,*map(int,f),u,v,len(sel),*(c for row in sel for c in row),file=out)
print('instances',len(rows),flush=True)
