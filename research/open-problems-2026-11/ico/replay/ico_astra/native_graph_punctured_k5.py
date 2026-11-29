from native_graph_partition_atlas import *
def orbits():
 atlas=orbit_catalog();m=next(x for x,v in atlas.items()if v[0]==1);G=[list(map(int,r.split()))for r in(h/'eleven_native/H3target.dat').open()];im=lambda g,t:sum(1<<g[i]for i in range(30)if t>>i&1);stab=[g for g in G if im(g,m)==m];U={m^(1<<i)for i in range(30)if m>>i&1};j=[]
 while U:
  q=min(U);V={im(g,q)for g in stab};assert V<=U;j.append((q,V));U-=V
 print('K5-minus-one true edge',[(m0,len(v))for m0,v in j],flush=True);return j
if __name__=='__main__':
 for m,v in orbits():prep(m)
