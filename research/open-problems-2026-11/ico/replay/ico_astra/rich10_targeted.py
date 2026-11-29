from pathlib import Path
import gzip,json,os,sys,subprocess
p=Path(__file__).resolve().parent/'ten_rich10';args=sys.argv[1:];ex=args.pop(0);cap=int(args.pop(0));sel=set(map(int,args));Y=json.load(gzip.open(p/'native.gz','rt'));H=Path('/tmp/ico_gall30.dat').read_text().splitlines();H=H[:3+int(H[2])];w0=ex=='robustNative10';groups=[(i,h,n,m,[f'r0p{int(not w0)}_{i}_{m}'+v[0],*v[1:]])for i,h,n,v,w,ac in Y if i in sel for m in(w if w0 else ac)];fname=p/f'native_ph_{int(not w0)}_target_{ex}_{min(sel)}.log';withenv=dict(os.environ,ICO_MINFAILED='11')
with fname.open('a')as f:
 for i,h,n,m,v in groups:subprocess.run(['/tmp/ico9sixpure/'+ex,str(cap),'8'],input='\n'.join(H+['1',*v])+'\n',text=True,env=withenv,stdout=f,stderr=subprocess.DEVNULL,check=True)
