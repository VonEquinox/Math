from verify_seven_syndrome import *
import subprocess
P0=Path(__file__).resolve().parent if 'Path'in globals() else __import__('pathlib').Path(__file__).resolve().parent
def idx(x):
 return sum((((x>>i)&1)+2*((x>>(i+15))&1))*3**i for i in range(15))
if __name__=='__main__':
 code=' '.join(map(str,map(idx,gen)));subprocess.run([P0/'ternary_table',*sys.argv[1:]],input=code,text=True,check=True)
