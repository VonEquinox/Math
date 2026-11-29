from eight_selected_physical import data,h
import subprocess,sys,os
if __name__=='__main__':
 I=set(map(int,sys.argv[2:]));p=subprocess.run(['/tmp/ico_8mono',sys.argv[1],'8'],input=data(I),cwd=h,text=True,env=dict(os.environ,ICO_MINFAILED='10',ICO_PHYSICAL_TEN='0'));raise SystemExit(p.returncode)
