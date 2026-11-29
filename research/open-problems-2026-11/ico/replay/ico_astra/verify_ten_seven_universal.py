"""Fresh native origin, all source independent incidence, fully real numerical common-height and restricted role quotas. Reject no SAT timeout. Standard run replays the role theorem; --deep includes all previous rank, moving height and degree-four strata needed to infer the ten-direction bound."""
from pathlib import Path
import subprocess,sys,os,tempfile,json
from original16_direct_geometry import build
h=Path(__file__).resolve().parent
def r(*a):
 p=subprocess.run([str(x)for x in a],cwd=h,check=True)
def main():
 with tempfile.TemporaryDirectory(prefix='icoheavy3')as d:
  t=Path(d);build(t);assert set((t/'maps').read_text().splitlines())==set((h/'original16_native_maps.dat').read_text().splitlines());print('PASS all directed native chord maps identified from raw regular coordinates',flush=True)
 r(sys.executable,'ten_seven_center3_real_faces.py','reverse');a=json.loads((h/'ten_seven_degree3_real_face.json').read_text());b=json.loads((h/'ten_seven_degree3_real_face_reverse.json').read_text());assert a==b
 r(sys.executable,'ten_seven_three_pair_box.py','--all','--replay');r(sys.executable,'verify_ten_seven_all_roles.py','--complete')
 if '--deep'in sys.argv:
  r(sys.executable,'verify_ten_six.py');r(sys.executable,'verify_original_three_defect.py');r(sys.executable,'verify_ten_seven_degree4.py');r(sys.executable,'verify_nine_five_structure.py')
 print('PASS universal no-ten-failure doubled-axis three-paired-lines plus four true off-axis singles motif for an eleven-source original six-dimensional outer. Combined with degree-four and small line counts, ten transverse directions require at least EIGHT collinear triples. Also both doubles must share a positive flat in the nine-direction exactly-five-triple stratum. Unrestricted xc remains 11 or 12.',flush=True)
if __name__=='__main__':main()
