from polar_ranktwo_five_relaxed import forced,S,O
import subprocess,sys
from pathlib import Path
def run():
 for tag,E in forced():
  E=sorted(E);edges=[[k for k,(a,b)in enumerate(E[:n])if S[a][j]==O or S[i][b]==O]for n,(i,j)in enumerate(E)];data=str(len(E))+'\n'+'\n'.join(' '.join(map(str,[i,len(z),*z]))for i,z in enumerate(edges));o=subprocess.run(['/tmp/ico_gfool2','7','20000000'],input=data,text=True,capture_output=True,check=True).stdout.strip().split();t=[E[int(a)]for a in o[3:]];print(tag,o[:3],t,flush=True)
if __name__=='__main__':run()
