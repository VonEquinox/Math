import ast,sys,re
s=open(sys.argv[1]).readline();prefix,params=s.split(' (',1);a,m,p,seed=map(int,prefix.split(':')[1].split());t=params[params.index(')')+1:].strip();u,v=t.replace('] [','];;[').split(';;');print(a,m,p);print('\n'.join(f'{x} {y}' for arr in (u,v) for x,y,_ in ast.literal_eval(arr)))
