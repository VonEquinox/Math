"""Measure rigorous 3D graph/trace guards on saved physical prefixes (not global proof)."""
from pathlib import Path
from collections import Counter
import sys,json
from seven19_three_hull_guard import guard
from seven19_saturated_folds import guard as plain

for z in map(Path,sys.argv[1:]):
    C=Counter()
    for f in sorted(z.glob('*.json')):
        o=json.loads(f.read_text());g=o['g'];S=tuple(map(int,o['H']))
        r,F=guard(g,S,True)
        s,G,_,_=plain(g,S,True)
        C['prefixes']+=1
        if r:
            C[r[0]]+=1
            continue
        if s:continue
        new=[m for m in F if not any(m&q==q for q in G)]
        C['prefixes improved']+=bool(new);C['new directional need masks']+=len(new)
    print(z,dict(C),flush=True)
