"""22 true native contacts on <=11 off-plane source points augment to a 19-body with at least eight native vertices, completely classified as four geometric models. Test only the 31/30 fully fixed original native-facet rows to obtain obstructions valid for a SUBSET of a larger eleven-source intermediate."""
import original18_six_native_nested as m,inspect,sys
def run(i):
 sg=inspect.getsource(m.data).replace("original18_six_witnesses","original19_contact_witnesses").replace('len(rows)==32-i','len(rows)==(31 if i==0 else 30)');n={};exec(sg,m.__dict__,n)
 s=inspect.getsource(m.go).replace('original18_six_nested_','original19_eight_nested_');nn={};exec(s,dict(m.__dict__,data=n['data']),nn);nn['go'](i)
if __name__=='__main__':run(int(sys.argv[1]))
