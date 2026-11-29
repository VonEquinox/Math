#!/usr/bin/env python3
"""Optional libz3 QF_FD scouting. UNSAT here is not a proof unless checked separately."""
import argparse
from ctypes import *
from residual_rrcb import *

def solve_status(one,two,n,k,timeout):
 q=CDLL('libz3.so.4')
 def f(n,r,t):
  a=getattr(q,n);a.restype=r;a.argtypes=t;return a
 mk=f('Z3_mk_config',c_void_p,[])
 cx=f('Z3_mk_context',c_void_p,[c_void_p])
 ev=f('Z3_eval_smtlib2_string',c_char_p,[c_void_p,c_char_p])
 cfg=mk();ctx=cx(cfg)
 o=['(set-logic QF_FD)',f'(set-option :timeout {timeout})','(set-option :sat.cardinality.solver true)']
 for j in range(n):
  o.extend([f'(declare-const x{j} Bool)',f'(declare-const y{j} Bool)',f'(assert (=> y{j} x{j}))'])
 o.append(f'(assert ((_ at-most {k}) '+''.join(f' x{j} y{j}' for j in range(n))+'))')
 def indices(x):
  while x:
   y=x&-x;x^=y;yield y.bit_length()-1
 for a in one:o.append('(assert (or '+' '.join('x'+str(j) for j in indices(a))+'))')
 for a in two:o.append('(assert ((_ at-least 2) '+' '.join(f'x{j} y{j}' for j in indices(a))+'))')
 o.append('(check-sat)')
 return ev(ctx,'\n'.join(o).encode()).decode()
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('--timeout',type=int,default=30000);a.add_argument('--state',default='121308943');args=a.parse_args()
 for d,B,C,S,r in smaller_screen():
  if B!=int(args.state):continue
  rect=rects(S)
  one,two=constraints(S,rect)
  print('state',d,B,C,'rects',len(rect),flush=True); print(solve_status(one,two,len(rect),11-d,args.timeout),flush=True)
