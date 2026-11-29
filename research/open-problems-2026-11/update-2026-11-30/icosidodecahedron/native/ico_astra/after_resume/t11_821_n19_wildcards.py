from pathlib import Path
import json,subprocess,tempfile
P=Path(__file__).resolve().parent
D=json.loads((P/'t11_821_n19_metadata.json').read_text())
with tempfile.TemporaryDirectory(prefix='ico_821_wild_')as d:
 ex=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_821_n19_wildcards.cpp','-o',ex],check=True)
 with (P/'t11_821_n19_wildcard_ordinary_candidates.dat').open('w')as f:
  subprocess.run([ex],input=(P/'t11_grid_inputs.dat').read_text()+' '.join(str(int(bool(s)))for s in D['RT'])+'\n',text=True,stdout=f,check=True)
