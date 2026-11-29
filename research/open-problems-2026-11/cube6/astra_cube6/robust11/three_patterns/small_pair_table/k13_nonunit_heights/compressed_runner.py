"""Lossless streaming version of still-open high-volume height jobs. HIGH emits exactly its former body to a named pipe; only its header is put on disk; Zstd compresses/decompresses the unchanged records under /tmp. LOW runs unmodified; its huge textual per-frame diagnostic is hashed and counted in flight. No large shared files. A bounded compressor failure yields no .done."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree
import sys,subprocess,os,threading,json,hashlib,resource
P=Path(__file__).resolve().parent;X=P/'k13m32';src=P.parent/'strict_search';J=json.loads((X/'all.json').read_text());h=int(sys.argv[1]);phase=int(sys.argv[2]);off=int(sys.argv[3])if len(sys.argv)>3 else 0;parts=int(sys.argv[4])if len(sys.argv)>4 else 1;env={**os.environ,'TARGET_K':'13','TARGET_M':'32'}
def run(*x,**kw):return subprocess.run([str(v)for v in x],check=True,**kw)
def bound():resource.setrlimit(resource.RLIMIT_FSIZE,(280<<20,280<<20))
def work(ident,z,tmp,hi,lo):
 f,a,b,c,e,B,T,H,G,R,loss,ss=z;dest=X/f'{ident}.done'
 if dest.exists():return
 with TemporaryDirectory(dir=tmp)as tmp2:
  d=Path(tmp2);hdr=d/'header';body=d/'header.part';zip=d/'body.zst';start=d/'hijobs';start.write_text(f'{X/f} {a} {b} {c} {e} {B} {hdr}\n');os.mkfifo(body);bad=[]
  def compress():
   try:
    with body.open('rb')as inp,zip.open('wb')as out:run('zstd','-q','-1','-T1','-c',stdin=inp,stdout=out,preexec_fn=bound)
   except BaseException as e:bad.append(e)
  w=threading.Thread(target=compress);w.start();run(hi,start,env=env,stdout=subprocess.DEVNULL);w.join();assert not bad,bad;v=list(map(int,hdr.read_text().split()));assert len(v)==7 and v[:5]==[h,a+b+c,e,B,T]
  tail=d/'tail';read=d/'input';os.mkfifo(tail);os.mkfifo(read);start.write_text(f'{X/f} {read} {tail}\n');L=0;digest=hashlib.sha256();last=b'';hit=[]
  def feed():
   try:
    with read.open('wb')as out:out.write(hdr.read_bytes());out.flush();run('zstd','-q','-d','-c',zip,stdout=out)
   except BaseException as e:bad.append(e)
  def collect():
   nonlocal L,last
   try:
    with tail.open('rb')as inp:
     for line in inp:
      digest.update(line);L+=1;last=line
      if line.startswith(b'TRUE'):hit.append(line.decode().strip())
   except BaseException as e:bad.append(e)
  s=threading.Thread(target=feed);u=threading.Thread(target=collect);s.start();u.start();ret=subprocess.run([str(lo),str(start)],env=env,stdout=subprocess.DEVNULL);s.join();u.join();end=last.decode().strip()
  if ret.returncode==7:
   assert hit;fn=P/f'candidate-height-{h}-job{ident}.txt';fn.write_text('\n'.join(hit)+'\n'+json.dumps(z));print('POTENTIAL YES; independently reconstruct before reporting',fn,flush=True);sys.exit(7)
  assert not bad and ret.returncode==0 and L==v[-1]+1 and end.startswith(f'COMPLETE {h} range 0 {v[-1]} labels {v[-2]}')and end.endswith('native systems zero')
  data=[ident,f,R,ss,loss,v,end,digest.hexdigest()];pending=dest.with_suffix('.compressed_pending');pending.write_text(json.dumps(data,separators=(',',':')));os.replace(pending,dest);print('COMPLETE',ident,'records',v[-1],'labelled',v[-2],'zstd scratch bytes',zip.stat().st_size,flush=True)
with TemporaryDirectory(prefix='euler-cube13stream-')as tmp:
 t=Path(tmp);copytree(src/'include',t/'include');copytree(src/'src',t/'src');f=t/'src/high.cpp';s=f.read_text();find='{ifstream src(t);o<<src.rdbuf();}o.close();remove(t.c_str());';assert s.count(find)==1;f.write_text(s.replace(find,'o.close();'));hi=t/'high';lo=t/'low'
 for a,b in [(t/'src/high.cpp',hi),(t/'src/low.cpp',lo)]:run('g++','-O3','-std=c++17',a,'-o',b)
 keys=[(i,z)for i,z in enumerate(J)if z[7]==h and bool(z[9][0])==phase and not(X/f'{i}.done').exists()and i%parts==off];keys=[v for v in keys if not os.environ.get('ALLOW_IDS') or v[0] in set(map(int,os.environ['ALLOW_IDS'].split(',')))];keys.sort(key=lambda v:(v[1][1]+v[1][2]+v[1][3],v[1][4],v[0]));print('genuine streaming jobs',len(keys),[i for i,z in keys],flush=True)
 for i,z in keys:work(i,z,t,hi,lo)
