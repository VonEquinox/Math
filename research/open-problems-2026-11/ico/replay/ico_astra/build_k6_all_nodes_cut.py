"""Use the proved full six-node dispersion instead of the earlier five-node
dispersion. Scoped ONLY to exact status hypotheses in this solver."""
from itertools import combinations
from pathlib import Path
import re,json,subprocess
p=Path(__file__).resolve().parent;e=json.load((p/'ten_nine/k6Native.json').open())['edge'];M=[sum(1<<i for i,(a,b)in enumerate(e)if v in(a,b))for v in range(6)];assert len(set(M))==6 and all(m.bit_count()==10 for m in M)
s=(p/'ten_nine/k6GraphCutNative9.cpp').read_text();s,c=re.subn(r'unsigned gcMasks\[\] = \{[0-9,]+\}', 'unsigned gcMasks[] = {'+','.join(map(str,M))+'}',s);assert c==1;s=s.replace('every actual failure cannot fit on any four K6 nodes','every actually failed edge cannot be confined to five K6 nodes');f=p/'ten_nine/k6All6CutNative9.cpp';f.write_text(s);subprocess.run(['g++','-O0','-g0','-fno-var-tracking','--param','ggc-min-expand=2','--param','ggc-min-heapsize=2048','-std=c++17','-I',str(p),f,'-o','/tmp/ico9sixpure/k6All6CutNative9'],check=True)
