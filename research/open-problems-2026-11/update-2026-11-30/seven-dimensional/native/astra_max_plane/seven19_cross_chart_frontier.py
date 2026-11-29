"""Independently check all positive-5D source branching by maximal incidence rank and a fixed 9 by 9 coefficient grid, avoiding the arrangement line/intersection generator completely. Match every full orbit of canonical physical source sets against the saved original branch. Can be followed by independent original full-labelled price and grid terminal checks."""
import seven19_expand_twofold as E
from seven19_grid_twofold_checker import chart
from pathlib import Path
import json,sys,tempfile
def check(g,k,orig,dst):
 E.chart=chart;dst=Path(dst);E.run(g,k,dst);expected={tuple(json.loads(f.read_text())['H'])for f in Path(orig).glob(f'{g}_*.json')};got={tuple(json.loads(f.read_text())['H'])for f in dst.glob(f'{g}_*.json')};assert got==expected;print('separate bounded Cramer source chart: all',len(got),'endpoints crossbound',flush=True)
if __name__=='__main__':check(*sys.argv[1:])
