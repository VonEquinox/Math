from pathlib import Path
import json,os,subprocess,tempfile
P=Path(__file__).resolve().parent
H=Path(os.getenv('ICO_BASE',str(P.parent.parent/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_astra'))).resolve()
F=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());E=[e for e,m in json.loads((P/'rank5_all_real_graphs.json').read_text())if m[0][-1]==26]
P5={sum(1<<j for j in (*J,k))for J,k,_ in json.loads((P/'t10_s3_pure_plane_capacity_candidates.json').read_text())}
assert len(P5)==12
F=F['2']+F['4']+sorted(P5)
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
I=[*(r for row in K for r in row),len(F),*F,len(E),*(r for a in E for q in a for r in q)]
with tempfile.TemporaryDirectory(prefix='ico_26_threedir_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_w26_saturated.cpp','-o',exe],check=True)
 with (P/'t10_s3_three_w26_saturated_candidates.dat').open('w')as g:subprocess.run([exe],input=' '.join(map(str,I))+'\n',text=True,stdout=g,check=True)
