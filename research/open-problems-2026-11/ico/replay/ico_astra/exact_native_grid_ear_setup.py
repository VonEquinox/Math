"""Add rectangular 2x2 ears to every unclosed N18 z6 chart. If u,v are new and i,j already old, three native bridges (u,j),(i,v),(u,v), with marked old(i,j), determine the two simultaneous sources exactly once their three native labels are chosen."""
from pathlib import Path
import inspect,sys,json
from original16_final_graphs import program
h=Path(__file__).resolve().parent;d=h/'original18_six_native'
def go():
 C=json.loads((d/'catalog.json').read_text());s=inspect.getsource(program).replace('def program(p,q,cols):','def p3(p,q,cols):').replace('X[b][i]],4)','X[b][i]],3)');v={};exec(s,program.__globals__,v);p3=v['p3'];W={3:[],4:[]};IDS={3:[],4:[]}
 for z,p,q,i,n,idx,rr,cc in C:
  if rr+cc==p+q:continue
  row=list(map(int,(d/f'graph_6_{p}.dat').read_text().splitlines()[i].split()));c=row[2:];_,(tr,S0,rr,cc,rs,cs)=(program if n==4 else p3)(p,q,c);X=[[b>>i&1 for b in c]for i in range(p)];X=list(zip(*X))if tr else X;r=rs[:rr];c=cs[:cc];ops=list(S0)
  while len(r)+len(c)<p+q:
   step=None
   for j in range(len(X)):
    if j not in r:
     m=sum(X[j][y]<<k for k,y in enumerate(c))
     if m.bit_count()>=2:step=(0,m);r.append(j);break
   if not step:
    for j in range(len(X[0])):
     if j not in c:
      m=sum(X[x][j]<<k for k,x in enumerate(r))
      if m.bit_count()>=2:step=(1,m);c.append(j);break
   if not step:
    for u in range(len(X)):
     for v0 in range(len(X[0])):
      if u in r or v0 in c or not X[u][v0]:continue
      a=sum(X[u][y]<<k for k,y in enumerate(c));b=sum(X[x][v0]<<k for k,x in enumerate(r))
      if not any(X[x][y]and a>>j&1 and b>>i&1 for i,x in enumerate(r)for j,y in enumerate(c)):continue
      assert max(a,b)<1024;step=(2,(b<<10)|a);r.append(u);c.append(v0);break
     if step:break
   assert step is not None;ops.append(step)
  W[n].append(' '.join(map(str,[len(W[n]),len(r),len(c),len(ops),*[u for t in ops for u in t]])));IDS[n].append(idx);print(n,idx,'new 2x2 ear plan',ops[len(S0):],flush=True)
 for n in [3,4]:(d/f'ear_prog{n}.dat').write_text('\n'.join(W[n])+'\n')
 (d/'ear_ids.json').write_text(json.dumps(IDS)+'\n');assert len(IDS[3])==1 and len(IDS[4])==4
if __name__=='__main__':go()
