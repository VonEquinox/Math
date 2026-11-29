"""Combine only independently anchored whole-dictionary exclusions. Distinct signed copies cannot be eliminated by counts of incomplete runs. Any interrupted DFS line is ignored."""
from nearfull_frozen_snapshot import now,h,Counter
import sys
def collect():
 r=now();n={int(t[0]):int(t[4]) for l in (h/'eight_reduced_30.dat').open() if(t:=l.split())};assert len(n)==151197
 def remove(label,x):
  print(label,'whole dictionary ids',len(x),'net on live frontier',len(r&x),flush=True);r.difference_update(x)
 for name,log,m in [('eight_virtual_nearfull','eight_virtual_nearfull.log',40),('eight_virtual_18only5','eight_eighteen_five_transfer.log',39)]:
  d=[]
  for p in ['', '_alternate']:d.append({int(t[0])for l in(h/(name+p+'.dat')).open()if(t:=l.split())and t[1]=='1'})
  assert len(d[0]&d[1])==m and 'two weak-order enumerations'in(h/log).read_text();remove(name,d[0]&d[1])
 a=set(map(int,(h/'eight_18five_axis_ids.dat').read_text().split()));assert len(a)==2 and 'signed/raw 4313 all representatives excluded 2'in(h/'eight_eighteen_five_transfer.log').read_text();remove('18 requires five actual in the plane',a)
 src=set(map(int,(h/'eight_focus0642_ids.dat').read_text().split()));assert len(src)==1782
 geom={int(t[0].split('_')[1])for f in sorted(h.glob('eight_geometry_focus0642_?.log'))for l in f.read_text().splitlines(keepends=True)if l.endswith('\n')and(t:=l.split())and t[-1]=='NONE'};assert geom<=src;remove('extra individually exhausted physical dictionaries',geom)
 raw={};sol={}
 for f in sorted(h.glob('eight_native_common_marks_?.dat')):
  for l in f.open():
   row=list(map(int,l.split()));o,i,k=row[:3];assert o not in raw and k in [0,1,2];raw[o]=(i,k);sol.setdefault(i,[]).append(k)
 assert len(raw)==4313 and set(sol)==src and sum(k==0 for i,k in raw.values())==428 and '34504 physical axes exactly match'in(h/'eight_native_circuit_grid_independent.log').read_text()
 dead={i for i,L in sol.items()if all(k==0 for k in L)};assert len(dead)==89
 if (h/'eight_shared_mark_fully_excluded_ids.dat').exists():
  assert dead==set(map(int,(h/'eight_shared_mark_fully_excluded_ids.dat').read_text().split())) and 'PASS independently certified all 428'in(h/'eight_shared_mark_cores.log').read_text()
  print('fixed 428 SAT cores double-certified by Python literal capacity and integral DFS',flush=True)
 remove('globally shared choice of thirty true native representatives',dead)
 print('PASS true six-dimensional original eight-direction branch ONLY; all',len(n),'prior 06:27',1989,'now',len(r),'additional since prior',1989-len(r),'total excluded',len(n)-len(r),'remaining by exact positive circuit count',sorted(Counter(n[i]for i in r).items()),flush=True)
 return r
if __name__=='__main__':
 r=collect()
 if len(sys.argv)>1:(h/sys.argv[1]).write_text(' '.join(map(str,sorted(r)))+'\n')
