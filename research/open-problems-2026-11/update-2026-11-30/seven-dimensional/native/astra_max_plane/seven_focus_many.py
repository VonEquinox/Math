from seven_round_search_many import go
import sys
for j in map(int,sys.argv[3:]):
 go(sys.argv[1],j,j,532,int(sys.argv[2]))
