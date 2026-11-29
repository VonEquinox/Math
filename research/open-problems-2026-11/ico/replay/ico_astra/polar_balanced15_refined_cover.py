from polar_balanced15_polytope import *
from refined_cnf import encode
def run(k):
 x=json.loads((h/'polar_balanced15_target_slack.json').read_text());S=[[tuple(map(Q,a))for a in z]for z in x['S']];anchor=[(22,14),(15,3),(27,2),(8,13),(29,12),(25,10),(6,11),(30,4)];assert all(S[i][j]!=O for i,j in anchor)and all(S[i][b]==O or S[a][j]==O for (i,j),(a,b)in combinations(anchor,2));dest=Path('/tmp/ico_bal15target'+str(k)+'.cnf');encode(S,k,dest,anchor,private=True,close=True,extras=False)
if __name__=='__main__':run(int(sys.argv[1]))
