from pathlib import Path
import json,os,subprocess,tempfile
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
F=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());C=[x for a in F.values()for x in a]
G=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
E=json.loads((P/'rank5_all_real_graphs.json').read_text())
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
I=[*(x for p in K for x in p),len(C),*C,len(G)]
for a,B,T,U in G:I.extend((*T,*(x*y for x,y in a)))
I.append(len(E))
for y,m in E:I.extend((m[0][-1],max(x for r in y for x in r)+1,*(x for r in y for x in r)))
with tempfile.TemporaryDirectory(prefix='ico_three_graphs_')as d:
 f=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_native_match.cpp','-o',f],check=True)
 with (P/'t10_s3_three_native_match_candidates.dat').open('w')as out:
  subprocess.run([f],input=' '.join(map(str,I))+'\n',text=True,stdout=out,check=True)
