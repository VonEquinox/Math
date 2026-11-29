from pathlib import Path
import re,subprocess,sys
p=Path(__file__).resolve().parent;f=Path('/tmp/euler-13atom-fast.cpp');base=f.read_text();inc=p.parent.parent/'strict_search/include';hdr='\n'.join('#include <'+x+'>' for x in 'algorithm array bitset cassert cstdint cstdlib cstring fstream functional iostream iterator limits map numeric queue set sstream string tuple unordered_map unordered_set utility vector'.split())
base=base.replace('#include <bits/stdc++.h>',hdr);targets=sorted(inc.glob('*.hpp'))
for q in targets:
 if str(q) not in base:continue
 src=q.read_text().replace('#include <bits/stdc++.h>','').replace('#pragma once','')
 base=base.replace('#include "'+str(q)+'"',src)
f1=f.with_name('euler-13atom-lean.cpp');f1.write_text(base);subprocess.run(['g++','-std=c++17','-O1','--param','ggc-min-expand=5','--param','ggc-min-heapsize=2048',str(f1),'-o','/tmp/euler-13atom-fast'],check=True)
