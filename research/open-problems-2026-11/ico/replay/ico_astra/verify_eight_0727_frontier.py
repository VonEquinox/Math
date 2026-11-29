"""Deduplicated from the signed/canonical 06:57 freeze, not a sum of independently overlapping pipelines. Only completed real geometry and full checked whole-dictionary reductions. Save ordinary/geometric and Hall-only marginal counts separately."""
from pathlib import Path
from collections import Counter
import sys
h=Path(__file__).resolve().parent
def freeze():
 R=set(map(int,(h/'eight_0657_remaining.dat').read_text().split()));assert len(R)==1353 and 'now 1353' in(h/'eight_frontier_0657_final.log').read_text()
 n={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())};assert len(n)==151197
 def cut(k,x):
  print(k,'gross',len(x),'marginal on yet live',len(x&R),flush=True);R.difference_update(x)
 geom={int(t[0].split('_')[1])for prefix in ['0627','0642','0705']for f in(h.glob('eight_geometry_focus'+prefix+'_?.log'))for l in f.read_text().splitlines(keepends=True)if l.endswith('\n')and(t:=l.split())and t[-1]=='NONE'};cut('all freshly completed full physical candidate DFS first',geom)
 A={int(t[0])for l in(h/'eight_virtual_real19.dat').open()if(t:=l.split())and t[1]=='1'};B={int(t[0])for l in(h/'eight_virtual_real19_alternate.dat').open()if(t:=l.split())and t[1]=='1'};assert 'two weak-order enumerations'in(h/'eight_physical19_virtual_check.log').read_text();cut('full19 angular weak-order double replay',A&B)
 P=set(map(int,(h/'eight_real19_8axis.dat').read_text().split()));cut('actual8 source axes full19 and signed whole two-shore frontier26',P)
 K=set(map(int,(h/'eight_hall_merged_exclusions.dat').read_text().split()));assert len(K)==2 and 'raw obstructed by exact Hall alone'in(h/'eight_independent_hall_kuhn.log').read_text();cut('pure true nineteen-source Hall membership',K)
 S=set(map(int,(h/'eight_all_lex_twice_excluded.dat').read_text().split()));assert len(S)==35 and K<=S and 'row differences with fuller known geometry 0'in(h/'eight_all_lex_augmented.log').read_text();cut('further true lex-axis side capacities and Hall',S)
 if (h/'eight_nested_numeric_dead.dat').exists()and 'PASS all full true-width11 numeric nested' in(h/'eight_nested_numeric_verified.log').read_text():
  J=set(map(int,(h/'eight_nested_numeric_dead.dat').read_text().split()));cut('shared native choice scalar capacity cores with independent exact integer DFS',J)
 print('FROZEN PASS six-dimensional actual original P eight-direction subfamily only: prior 1353, remaining',len(R),'additional',1353-len(R),'excluded total',151197-len(R),'by real positive circuits',sorted(Counter(n[i]for i in R).items()),flush=True)
 return R
if __name__=='__main__':
 R=freeze()
 if len(sys.argv)>1:(h/sys.argv[1]).write_text(' '.join(map(str,sorted(R)))+'\n')
