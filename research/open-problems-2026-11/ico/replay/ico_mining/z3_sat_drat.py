"""Call local libz3 SAT solver on DIMACS; output is merely candidate proof."""
import sys
from ctypes import *
q=CDLL('libz3.so.4')
def f(n,r,t):
 a=getattr(q,n);a.restype=r;a.argtypes=t;return a
g=f('Z3_global_param_set',None,[c_char_p,c_char_p])
mk=f('Z3_mk_config',c_void_p,[])
cx=f('Z3_mk_context',c_void_p,[c_void_p])
tactic=f('Z3_mk_tactic',c_void_p,[c_void_p,c_char_p])
tinc=f('Z3_tactic_inc_ref',None,[c_void_p,c_void_p])
newsolver=f('Z3_mk_solver_from_tactic',c_void_p,[c_void_p,c_void_p])
sinc=f('Z3_solver_inc_ref',None,[c_void_p,c_void_p])
file=f('Z3_solver_from_file',None,[c_void_p,c_void_p,c_char_p])
check=f('Z3_solver_check',c_int,[c_void_p,c_void_p])
sd=f('Z3_solver_dec_ref',None,[c_void_p,c_void_p])
def main(cnf,proof,timeout='120000'):
 for n,v in [('sat.drat.file',proof),('sat.drat.binary','false'),('sat.drat.check_unsat','false'),('timeout',timeout),('sat.random_seed','0')]:
  g(n.encode(),v.encode())
 cfg=mk();c=cx(cfg);t=tactic(c,b'sat');tinc(c,t);s=newsolver(c,t);sinc(c,s)
 file(c,s,cnf.encode())
 err=check(c,s)
 print(err,flush=True)
 sd(c,s)
if __name__=='__main__':main(*sys.argv[1:])
