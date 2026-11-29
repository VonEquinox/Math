from polar_ranktwo_fourline_outside import *
import tempfile
from pathlib import Path

def run(K):
 f=h/('polar_ranktwo_fourline_ext_'+'_'.join(map(str,K))+'.json');X=json.loads(f.read_text());E=list(map(tuple,X['E']));Y=dd(K,'/tmp/ico_polar_dd')[0];finish=[];C=X['cases']
 for k in C:
  q=10-k['s']
  for idx,ratio in k['weak']:
   t=int(k['worst'][idx]);need=[e for i,e in enumerate(E)if not(t>>i&1)];M=sorted({tuple(i for i,(a,b)in enumerate(need)if r>>a&c>>b&1)for r,c in Y}-{()});m=len(need);rr=[];cc=[]
   for i,v in enumerate(M):rr.extend([i]*len(v));cc.extend(v)
   A=csr_matrix((np.ones(len(rr),dtype=np.int8),(rr,cc)),shape=(len(M),m));lp=linprog(-np.ones(m),A_ub=A,b_ub=np.ones(len(M)),bounds=(0,None),method='highs');assert lp.success;w=np.rint(lp.x*1e7).astype(np.int64).tolist();cap=max(sum(w[i]for i in v)for v in M);assert (q-1)*cap<sum(w)<=q*cap;u=[f'{m} {len(M)} {cap}']+[f'{v} 0'for v in w]+[' '.join(map(str,[len(v),*v]))for v in M];text='\n'.join(u)+'\n';out=subprocess.run(['/tmp/ico_polar_fixedN',str(q),'60'],input=text,text=True,check=True,capture_output=True).stdout.strip();print('K',K,'slots',k['s'],'case',idx,'demand/cap',sum(w),cap,'logical outside binary cover only',out,flush=True);finish.append([k['s'],idx,need,w,cap,out]);
 (h/('polar_ranktwo4L_integer_'+'_'.join(map(str,K))+'.json')).write_text(json.dumps(finish,separators=(',',':'))+'\n')
if __name__=='__main__':run(tuple(map(int,sys.argv[1:])))
