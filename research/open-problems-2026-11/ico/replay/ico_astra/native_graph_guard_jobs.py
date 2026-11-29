from pathlib import Path
import json
p=Path(__file__).resolve().parent/'nativeGraph';q=json.load((p/'K5capGuards.json').open())['case'];A=[int(x)for x in q];A.sort(key=lambda a:(-a.bit_count(),a));(p/'K5guardJobs').write_text(''.join(f'{i} {q[str(i)]}\n'for i in A))
