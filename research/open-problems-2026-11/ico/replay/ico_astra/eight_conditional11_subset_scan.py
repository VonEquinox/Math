"""Conservatively re-separate shared marks on an 11-source subgrid, using the newly proved <=21 conditional native contacts instead of unconstrained <=22. Never treat unknown real positions as required positive incidence."""
from eight_width11_nested_capacity import *
import inspect
def go(k,n):
 import eight_width11_nested_capacity as w
 c=inspect.getsource(w.source).replace('if(t<=14)ans=min(ans,25);if(t<=13)ans=min(ans,24);','if(t<=14)ans=min(ans,25);if(t<=13)ans=min(ans,24);if(t<=12)ans=min(ans,23);if(t<=11)ans=min(ans,21);')
 z={};exec(c,w.__dict__,z)
 ss=inspect.getsource(w.run).replace('eight_global_nested_capacity_','eight_conditional11_subset_').replace('eight_0705_remaining.dat','eight_0715_remaining.dat').replace("'500','12'","'400','9'")
 nn={};exec(ss,dict(w.__dict__,source=z['source']),nn);nn['run'](k,n)
if __name__=='__main__':go(*map(int,sys.argv[1:]))
