from ctypes import c_void_p,c_int,c_char_p
from z3_sat_drat import f,g,mk,cx,tactic,tinc,newsolver,sinc,file,check,sd
import sys
from pathlib import Path
mm=f('Z3_solver_get_model',c_void_p,[c_void_p,c_void_p]);mt=f('Z3_model_to_string',c_char_p,[c_void_p,c_void_p])
fname,lim= sys.argv[1:3]
g(b'timeout',lim.encode())
if len(sys.argv)>3:
 g(b'sat.drat.file',sys.argv[3].encode());g(b'sat.drat.binary',b'false');g(b'sat.drat.check_unsat',b'true')
c=cx(mk());t=tactic(c,b'sat');tinc(c,t);s=newsolver(c,t);sinc(c,s);file(c,s,fname.encode());r=check(c,s);print('native Z3 C API result',r,flush=True)
if r==1:
 v=mt(c,mm(c,s));Path(fname+'.model').write_bytes(v);print('candidate SAT model written',flush=True)
sd(c,s)
