"""Compile a small exact original-coordinate certificate from a discovery run. Separate seven19_seed_price_replay.py does not read discovery outputs."""
from pathlib import Path
import json,numpy as np,sys
def go(orb,root,dst):
 o=Path(orb);t=json.loads((o/'spec.json').read_text());v=json.loads((o/'int.json').read_text());obs=t['ob'];Y=[0]*127
 for b,j in zip(obs,v['y']):
  for s in b:Y[s-1]=j
 k=t['K'];i=t['i'];g=t['G'];p=Path(root);ln=(p/'input').read_text().splitlines();h=[ln[2+j].split()for j in t['core']];H=[str(int(b[0])+(int(b[1])<<64))for b in h];Path(dst).write_text(json.dumps(dict(g=g,K=k,i=i,H=H,y=Y),separators=(',',':')))
if __name__=='__main__':go(*sys.argv[1:])
