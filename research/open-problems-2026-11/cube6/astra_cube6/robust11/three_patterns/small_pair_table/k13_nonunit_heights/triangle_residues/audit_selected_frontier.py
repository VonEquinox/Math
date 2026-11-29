"""Exact same reconstruction / root proof as audit_deep_lanes.py, restrict the outer identifiers before checking, and never overwrite the full census. Arguments: comma-separated suites, unique report stem. Authenticates original 35-entry signals, all expanded orbits, counters and recorded method's positive controls."""
from pathlib import Path
import sys,collections
p=Path(__file__).resolve().parent;ids=set(sys.argv[1].split(','));name=sys.argv[2];assert name.isalnum() and ids
src=(p/'audit_deep_lanes.py').read_text()
src=src.replace('yield r\n','if r["outer"]in ids:yield r\n')
src=src.replace("sys.argv=cur;known", "sys.argv=cur;known")
src=src.replace("if len(sys.argv)>1 and sys.argv[1]=='save':(p.parent/'native_layers/h8-price-lane-complete.log')", "if True:(p.parent/('native_layers/h8-selected-'+name+'.log'))")
src=src.replace("assert ('PASS '+c+' recovered real witness')in ctl.read_text();","assert ('PASS '+c+' recovered real witness')in cachedread(ctl);")
from functools import lru_cache
@lru_cache(None)
def cachedread(f):return f.read_text()
exec(compile(src,str(p/'audit_deep_lanes.py'),'exec'))
