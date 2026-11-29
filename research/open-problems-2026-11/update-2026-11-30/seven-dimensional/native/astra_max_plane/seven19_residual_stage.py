"""Create the remaining original Walsh frequencies without ever marking quotient YES as proof; call in independent stage, store the original-to-local correspondence."""
from pathlib import Path
import sys,json
def sel(pr,root,out,initial=None):
 P=Path(pr).read_text().splitlines();ids=list(range(len(P)))if initial is None else json.loads(Path(initial).read_text());assert len(ids)==len(P);st={};rem=[]
 for k,l in enumerate(P):
  f=Path(root)/f'case{k:04d}.json';v=json.loads(f.read_text())['st']if f.exists()else 'missing';st[v]=st.get(v,0)+1
  if v!='NO':rem.append(k)
 path=Path(out);path.mkdir(exist_ok=True,parents=True);(path/'ids').write_text(json.dumps([ids[k]for k in rem]));(path/'spec').write_text(''.join(P[k]+'\n'for k in rem));print(str(root),st,'all residual true source profiles',len(rem),flush=True)
if __name__=='__main__':sel(*sys.argv[1:])
