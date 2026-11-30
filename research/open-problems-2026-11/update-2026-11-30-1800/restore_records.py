"""Restore individual evidence files after verification; never executes sources."""
from pathlib import Path, PurePosixPath
import argparse, base64, gzip, hashlib, json

root = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("destination", type=Path)
p.add_argument("--prefix", default="", help="Restore only original record paths with this prefix")
a = p.parse_args()
out = a.destination.resolve()
def safe(p):
    q = PurePosixPath(p)
    if q.is_absolute() or ".." in q.parts or not q.parts:
        raise ValueError(f"unsafe relative record path: {q}")
    return Path(*q.parts)
n = 0
for idx in sorted((root / "manifests").glob("encoded-records-*.json")):
    for item in json.loads(idx.read_text()):
        if not item["path"].startswith(a.prefix):
            continue
        raw = gzip.decompress(b"".join(
            base64.b64decode((root / safe(s)).read_text().strip(), validate=True)
            for s in item["chunks"]))
        if len(raw) != item["bytes"] or hashlib.sha256(raw).hexdigest() != item["sha256"]:
            raise ValueError(f"hash mismatch: {item['path']}")
        target = out / safe(item["path"])
        if not target.resolve().is_relative_to(out):
            raise ValueError("target escapes destination via symlink")
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(raw)
        n += 1
print(f"Restored and verified {n} native records.")
