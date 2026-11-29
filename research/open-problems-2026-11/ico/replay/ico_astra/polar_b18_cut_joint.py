from polar_b17_last_joint import run
import sys
if __name__=='__main__':
 k,r=map(int,sys.argv[1:3]);run(0,int(sys.argv[3])if len(sys.argv)>3 and sys.argv[3].isdigit()else 1200,'--replay'in sys.argv,k,r,f'polar_b18_joint_{k}_{r}')
