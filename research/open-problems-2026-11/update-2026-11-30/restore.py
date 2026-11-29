#!/usr/bin/env python3
"""Verify/copy the named proof inputs. This program does not invoke any proof script."""
import argparse, base64, gzip, hashlib, io, json, shutil
from pathlib import Path, PurePosixPath
ROOT=Path(__file__).resolve().parent
TOPICS=('seven-dimensional','icosidodecahedron','nmf-completion','clifton-huang')
def sha(b):return hashlib.sha256(b).hexdigest()
def safe(s):
    p=PurePosixPath(s)
    if p.is_absolute() or '..' in p.parts or not p.parts or s!=str(p):
        raise ValueError(('unsafe path',s))
    return Path(*p.parts)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('topic',choices=TOPICS)
    p.add_argument('--out',type=Path,help='write to a fresh or equivalent output directory or omit to verify')
    p.add_argument('--group',action='append',help='restrict proof record groups; native files are always included')
    a=p.parse_args(); src=ROOT/a.topic
    if a.out: a.out.mkdir(parents=True,exist_ok=True)
    count=0; total=0; seen={}
    def give(name,b):
        nonlocal count,total
        part=safe(name)
        d=sha(b)
        if part in seen:
            if seen[part]!=d: raise ValueError(('mismatched duplicate input',name))
            return
        seen[part]=d; count+=1;total+=len(b)
        if a.out:
            dest=a.out/part
            if a.out.resolve() not in dest.resolve().parents: raise ValueError(dest)
            dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():
                if dest.read_bytes()!=b: raise FileExistsError(('will not overwrite different file',dest))
            else:dest.write_bytes(b)
    for f in sorted((src/'native').rglob('*')):
        if f.is_file(): give(f.relative_to(src/'native').as_posix(),f.read_bytes())
    for index in sorted((src/'records').glob('*/index.json')):
        if a.group and index.parent.name not in a.group:continue
        spec=json.loads(index.read_bytes())
        if spec['codec']!='gzip-jsonl':raise ValueError(spec['codec'])
        chunks=[]
        for s in spec['parts']:
            part=safe(s)
            if len(part.parts)!=1:raise ValueError(s)
            chunks.append((index.parent/part).read_bytes())
        raw=b''.join(chunks)
        if sha(raw)!=spec['archive_sha256']:raise ValueError(('compressed SHA mismatch',index))
        actual_n=0; actual_bytes=0; rows=[]
        with gzip.GzipFile(fileobj=io.BytesIO(raw)) as gz:
            for line in gz:
                name,digest,kind,s=json.loads(line)
                if kind not in ('text','base64'):raise ValueError(kind)
                b=s.encode() if kind=='text' else base64.b64decode(s,validate=True)
                if sha(b)!=digest:raise ValueError(('file SHA mismatch',name))
                give(name,b);actual_n+=1;actual_bytes+=len(b)
                rows.append(f'{digest}\t{len(b)}\t{name}\n')
        expected=[]
        for ix in sorted(index.parent.glob('paths-*.tsv')):
            with ix.open(encoding='utf-8') as f:
                if f.readline()!='sha256\tbytes\tpath\n':raise ValueError(ix)
                expected+=f.readlines()
        if (actual_n,actual_bytes)!=(spec['record_count'],spec['uncompressed_native_bytes']) or rows!=expected:
            raise ValueError(('manifest mismatch',index))
    print(f'PASS {a.topic}: {count:,} named files, {total:,} native bytes; '+('materialized' if a.out else 'verified only'))
if __name__=='__main__':main()
