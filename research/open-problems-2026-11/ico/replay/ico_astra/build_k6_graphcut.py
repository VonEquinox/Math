from pathlib import Path
import subprocess,json,sys
from itertools import combinations
h=Path(__file__).resolve().parent;G=json.load((h/'ten_nine/k6Native.json').open())['edge'];Y=[sum(1<<j for j,(a,b)in enumerate(G)if a not in s or b not in s)for s in combinations(range(6),4)];assert len(set(Y))==15 and all(x.bit_count()==18 for x in Y);D=h/'ten_nine'
for k in map(int,sys.argv[1:]or[9,10]):
 src=(D/f'k6AmplitudeNative{k}.cpp').read_text();z=(h/'native_k6_graph_cut.hpp').read_text().replace('MASKS_HERE',','.join(map(str,Y)));src=src.replace('bool rec(M used,M pending)',z+'\nbool rec(M used,M pending)').replace('if(!pending)return acTest(used,pending);','if(!pending)return gcCheck(used,pending)&&acTest(used,pending);').replace('if(!svCheck(used,pending)||!sfcCheck','if(!gcCheck(used,pending)||!svCheck(used,pending)||!sfcCheck').replace('<<" K6-real','<<" true-K6graph-cut "<<gcReject<<" true-K6graph-trim "<<gcTrim<< " K6-real');f=D/f'k6GraphCutNative{k}.cpp';f.write_text(src);subprocess.run(['g++','-O1','-g0','-fno-var-tracking','--param','ggc-min-expand=2','--param','ggc-min-heapsize=2048','-std=c++17','-I',str(h),f,'-o',f'/tmp/ico9sixpure/k6GraphNative{k}'],check=True)
