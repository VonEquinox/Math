import subprocess, json
from collections import Counter
from pathlib import Path
p=Path(__file__).resolve().parent
S=json.loads(subprocess.check_output(['node',p/'nontransverse_all_exact_v8.js']))
print('raw exact sign profile counts',Counter((r[-1],r[0])for r in S['profiles']))
(p/'nontransverse_all_exact_v8_profiles.json').write_text(json.dumps(sorted(S['profiles']),separators=(',',':'))+'\n')
