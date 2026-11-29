"""Independent proof of an allowed ordinary support becoming impossible under joint balanced-column capacity (D=(0,2), genuine shared-end three-slot tree, covering envelope #0). Rebuild Γ0 atoms, enumerate complete basic fills by independent H->V (NOT indexed square minors); regenerate the true joint tree face with independent exact face-rank DD; verify a concrete SAT assignment and new DRAT from the two independently regenerated eight-rectangle formulas."""
from polar_rankone_four_line_cones import pre,calc,prlist,ref,h,ker,dd,S,O,one,neg
from polar_ranktwo_two_choices import gen
from functools import lru_cache,reduce
from operator import or_
from itertools import combinations
from collections import Counter
from pathlib import Path
from fractions import Fraction as Q
import json,tempfile,gzip,subprocess,os,sys

def main():
 sd=h.parent/'ico_mining/external/Cadical/build/cadical';assert sd.exists();subprocess.run(['g++','-std=c++17','-O3',h/'golden_inequality_dd_rank.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_balatom_altrank'],check=True);os.environ['ICO_JOINT_DD']='/tmp/ico_balatom_altrank';_,_,M,V=pre([]);X=json.loads((h/'polar_balanced_basic_fills.json').read_text());assert X['row_masks']==M and len(V)==72;needatom={};sizes=Counter()
 for j in range(32):
  face=sum(1<<i for i in range(30)if S[i][j]!=O);av=[k for k,r in enumerate(M)if not(r&~face)];assert X['columns'][j]['rays']==av
  mat=[tuple(V[k][i]for k in av)+(neg(S[i][j]),)for i in range(30)];basis=ker(mat);d=len(basis);coord=list(zip(*basis));rr=dd(set(coord),d);H={}
  from polar_rankone_five_bands import sumq,mul,div,sign
  def dot(a,b):return sumq(mul(t,u)for t,u in zip(a,b)if t!=O and u!=O)
  for r in rr:
   a=[dot(w,r)for w in coord];assert sign(a[-1])>0;fx=tuple((k,div(u,a[-1]))for k,u in zip(av,a)if u!=O);assert fx not in H;H[fx]=1
  saved={tuple((k,(Q(b),Q(c)))for k,b,c in f)for f in X['columns'][j]['fills']};assert set(H)==saved;sizes[len(H)]+=1
  for i in range(30):
   if S[i][j]==O:continue
   z={sum(1<<k for k,u in f if (M[k]>>i)&1)for f in H};assert 0 not in z;needatom[i,j]=[a for a in z if not any(b!=a and not(b&~a)for b in z)]
 print('PASS all 32 physical target-column basic representations independently via ordered-field H-to-V not basis enumeration:',dict(sizes),flush=True)
 D=(0,2);E=sorted(e for e in needatom if e[1]not in D);P=prlist(D);assert P[7]==(1,4,5);basis=[V[k]for k in ref(list(zip(*V)))[0]];F=calc(D,7,P[7],basis)['face_tuples'];assert len(F)==198;ee={(i,j):1<<k for k,(i,j)in enumerate(E)}
 @lru_cache(None)
 def rect(r,c):return sum(v for (i,j),v in ee.items()if r>>i&c>>j&1)
 @lru_cache(None)
 def rr(r):return sum(1<<k for k,m in enumerate(M)if not(m&~r))
 shapes=[(reduce(or_,(rect(r,c)for r,c in t),0),t)for _,t in F];old=max((a for a,t in shapes),key=lambda a:(a.bit_count(),a));assert old.bit_count()==312;saturated=[]
 for a,t in shapes:
  if a&~old:continue
  avail=[reduce(or_,(rr(r)for r,c in t if c>>j&1),0)for j in range(32)];saturated.append(sum(v for (i,j),v in ee.items()if any(not(b&~avail[j])for b in needatom[i,j])))
 new=max(saturated,key=int.bit_count);assert all(not(s&~new)for s in saturated)and not(new&~old)and (len(E)-old.bit_count(),len(E)-new.bit_count())==(478,664);print('PASS independently at original maximal marked envelope #0 and ALL real compatible marked tree shapes below it; 478 original-support outside demands -> 664 joint-balance outside-demand cells.',flush=True)
 with tempfile.TemporaryDirectory(prefix='ico_joint_atom_audit_')as td:
  t=Path(td);cn=t/'orig.cnf';pf=t/'cert.drat';gen(E,[[old]],8,cn);x=subprocess.run([sd,'-q',cn],capture_output=True,text=True);assert x.returncode==10;a=set(int(v)for l in x.stdout.splitlines()if l.startswith('v ')for v in l.split()[1:])-{0};assert not(a&{-v for v in a});assert all(any(n in a for n in list(map(int,l.split()))[:-1])for l in cn.read_text().splitlines()if l and l[0]not in 'pc');print('PASS explicit eight-rectangle SAT witness on old ordinary support tested against EVERY clause.',flush=True)
  gen(E,[[new]],8,cn);pf.write_bytes(gzip.decompress((h/'polar_ranktwo2_numeric_drat/0_2_7_0_0.gz').read_bytes()));x=subprocess.run(['/tmp/ico_drattrim',cn,pf],capture_output=True,text=True,check=True);assert 's VERIFIED'in x.stdout;print(x.stdout[x.stdout.index('c detected empty'):].strip(),flush=True)
 print('PASS strict transfer: eight unrestricted outside support labels suffice at ordinary cover level for this actual candidate envelope but become impossible after the conservative per-column multi-marked Γ0 joint capacity relaxation. This is not the full D=(0,2) branch, nor unrestricted xc(P).',flush=True)
if __name__=='__main__':main()
