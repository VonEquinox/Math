"""Independently recover a private induced star-forest label assignment for every excluded whole shape in both comparisons; universal_colors7.cpp verifies each witness after solving."""
from pathlib import Path
from subprocess import run
w=Path(__file__).resolve().parent;old=w/'rank8_m43_frontier_qa';sol=w/'rank7fresh35/universal_colors7.bin'
for tag in ['mixed','edgeprefix']:
 z=w/('rank8_m43_'+tag+'_qa');n=0
 for f in sorted(z.glob('*.words')):
  b=(old/f.name).read_text().splitlines();s=set(f.read_text().splitlines());p,q=f.stem.split('_')[0].split('x')
  for t in b:
   if t in s:continue
   x=run([str(sol),p,q,'8'],input=(t+'\n').encode(),capture_output=True,check=True);assert not x.stdout and x.stderr.decode().strip()=='all-shape conflict coloring: 1/1 remainder 0'
   print(tag,f.name,'independent full-shape exact witness:',t.strip());n+=1
 assert n==7;print('PASS',n,'distinct excluded input witnesses on all signs in',tag,'sampling')
