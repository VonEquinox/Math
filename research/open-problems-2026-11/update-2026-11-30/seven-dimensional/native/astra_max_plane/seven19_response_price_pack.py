from pathlib import Path
import json,sys
def pack(path,dirs):
 out=Path(path);qs={}
 for folder in map(Path,dirs):
  for f in sorted(folder.glob('p*.json')):
   p=json.loads(f.read_text());q=tuple(p)
   if len(q)!=137 or not all(type(v)==int and v>=0 for v in q):continue
   qs[q]=None
 out.write_text(str(len(qs))+'\n'+''.join(' '.join(map(str,q))+'\n'for q in qs));print('immutable price snapshot',len(qs),flush=True)
if __name__=='__main__':pack(sys.argv[1],sys.argv[2:])
