from pathlib import Path
import json,sys
p=Path(__file__).resolve().parent/'k16m39';h=int(sys.argv[1]);assert h>=5;Z=json.loads((p/'jobs.json').read_text());rows=[]
for i,a in enumerate(Z):
 if a[7]!=h:continue
 f=p/f'{i}.log';assert f.exists(),i
 st=f.read_text().splitlines();hdr=list(map(int,st[0].split()));v=st[1].split();assert hdr[0]==i and st[1].startswith(f'COMPLETE {h} range 0 {hdr[-1]} labels {hdr[-2]}') and st[1].endswith('native systems zero')
 rows.append((1,hdr[-1],hdr[-2],*[int(v[v.index(s)+1])for s in('marks','upper','terminal','nodes')]))
print('PASS h',h,'all unit forced: residual budget',20-2*h,'lower than 12. frames/orbits/labels/marks/directions/terminal/nodes',list(map(sum,zip(*rows))))
