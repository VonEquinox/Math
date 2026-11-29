from ten_eight_native_reduced import *
def run(k):
 G=json.load((P/'final_three_frozen.json').open());I=G[k];h0=Path('/tmp/ico_gall30.dat').read_text().splitlines();h0=h0[:3+int(h0[2])];X=json.load(gzip.open(P/'deg3_e2_native.gz','rt'));dest=P/f'geom_e2_last3_{k}.log';seen=set()
 for try0,(de,i)in enumerate(I):
  [b]=X[str(i)];n=int(b[1].split()[1]);print('source',i,n,flush=True)
  with dest.open('a')as fd:subprocess.run(['/tmp/ico9sixpure/robustNative10','850000','8'],input='\n'.join(h0+['1',*b[1:]])+'\n',text=True,stdout=fd,stderr=subprocess.DEVNULL,check=True,env=dict(os.environ,ICO_MINFAILED='11'))
  if dest.read_text().splitlines()[-1].split()[-1]=='NONE':return
if __name__=='__main__':run(int(sys.argv[1]))
