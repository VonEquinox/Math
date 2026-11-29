"""Full native eight-label completion replay for original Walsh ids of a priced tier. Reconstructs real oriented normals from each raw 127-bit trace. Accepts only exhaustive NO (neither resource-limit OPEN nor a stopped prefix), and checks every printed count."""
from pathlib import Path
import re,os,sys,subprocess,json,tempfile
from seven19_packed_chain_input import make
P=Path(__file__).resolve().parent
def replay(geom,tab,ids,records,directory):
 d=Path(directory);cpp=d/'native-chain.cpp';exe=d/'native-chain';subprocess.run([sys.executable,P/'seven19_chain_fast.py',cpp],check=True)
 h='algorithm array vector set map numeric iostream fstream cstdint cassert cstdlib cstring tuple climits bitset queue stdexcept string utility';cpp.write_text(cpp.read_text().replace('#include <bits/stdc++.h>','\n'.join('#include <'+a+'>' for a in h.split())));subprocess.run(['c++','-O1','-std=c++17',cpp,'-o',exe],check=True)
 for si,rec in records.items():
  i=int(si);order,raw,total,partial=rec;assert len(order)==8 and sorted(order)==list('01234567')and total>0 and partial>0;inp=d/f'native{i}';make(geom,i,order,inp,tab,ids=ids)
  env={k:v for k,v in os.environ.items()if k!='SEVEN_CHAIN_STOP'};z=subprocess.check_output([exe,inp,str(total+5),str(partial+5)],text=True,env=env);res=re.fullmatch(r'(\d+) NO rows (\d+) groups (\d+) native (\d+) partial (\d+) levels((?: \d+/\d+){8})\n',z);assert res and int(res[2])==raw and int(res[4])==total and int(res[5])==partial,(i,z,rec);print('PASS eight-label native integer completion, original spectrum',i,z.strip(),flush=True)
