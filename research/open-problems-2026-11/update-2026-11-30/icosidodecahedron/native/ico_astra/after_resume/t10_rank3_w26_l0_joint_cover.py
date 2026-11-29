from real_rays import *
from original_eleven_cone_game import A
import subprocess,tempfile,json
E=tuple(tuple(e)for e in json.loads((H/'ten_nine/k6Native.json').read_text())['edge'])
X=json.loads((P/'t10_rank3_w26_m9_l0_raw.json').read_text())
with tempfile.TemporaryDirectory(prefix='ico26_l0_joint_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_rank3_w26_l0_joint_cover.cpp','-o',exe],check=True)
 I=[*(v for q in A for v in q),*(v for q in E for v in q),len(X)]
 for ix,b,e,R,D,g in X:I.extend((*R,*D))
 with (P/'t10_rank3_w26_l0_joint_cover_candidates.dat').open('w')as f:
  subprocess.run([exe],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)
