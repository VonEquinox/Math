"""Switch previously audited real arrangements to the different exact
occupancy/short budget for two dense actual classes plus two size-2 classes.
Files are variant sources, not edits to published or earlier proved code."""
from pathlib import Path
import subprocess
P=Path(__file__).resolve().parent
oldsets=['t10_s3_four_singleton_9root','t10_s3_four_singleton_8root','t10_s3_four_singleton_8root_external','t10_s3_four_singleton_7root']
for i,old in enumerate(oldsets):
 key=f't10_generic_2dense_2pair_stage{i}'
 s=(P/f'{old}.cpp').read_text()
 z=next(l for l in s.splitlines()if 'ww[0]!=5' in l)
 s=s.replace(z,' if(ww[0]!=5||ww[1]!=5||min(ww[2],ww[3])<3||max(ww[2],ww[3])>5||ww[2]+ww[3]<7)return;')
 z=next(l for l in s.splitlines()if 'sh[3]<'in l)
 s=s.replace(z,z.replace('min({sh[0],sh[1],sh[2]})<3||sh[3]<1','min(sh[0],sh[1])<3||min(sh[2],sh[3])<2'))
 (P/f'{key}.cpp').write_text(s)
 t=(P/f'{old}.py').read_text().replace(old+'.cpp',key+'.cpp').replace(old+'_candidates.dat',key+'_candidates.dat')
 (P/f'{key}.py').write_text(t)
 with(P/f'{key}.log').open('w')as f:subprocess.run(['python3','-u',P/f'{key}.py'],stdout=f,stderr=f,check=True)
 print(key,*(x.strip()for x in (P/f'{key}.log').open()if x.startswith('free type')),flush=True)
