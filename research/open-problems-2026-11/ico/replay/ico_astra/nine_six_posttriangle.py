"""Continue genuine original entity: don't repeat the independent analytic 369 + 2046 eliminations; keep deterministic DFS per-interval completion separate from both earlier runs. Reports only NONE, never OPEN or a node-limit."""
from pathlib import Path
from nine_six_pure_physical import h,D,L
import sys
def run(k,step,cap):
 s=(h/'nine_six_pure_hall_refine.py').read_text().replace("dest=L/f'sixR_{k}.log'","dest=L/f'sixT_{k}.log'").replace("L.glob('sixP_?.log')","L.glob('six[PR]_?.log')");s=s.replace(";B=[];env=dict(", ";done|=set(map(int,(L/'closed_square2211_ids.dat').read_text().split()))|set(__import__('json').loads((L/'triangle_pencil_candidates.json').read_text())['shape_all']);B=[];env=dict(");k0={'__file__':str(h/'nine_six_pure_hall_refine.py'),'__name__':'custom'};exec(s,k0);k0['run'](k,step,cap)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
