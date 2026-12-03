#!/usr/bin/env python3
"""Print pinned native graph commands, or replay the chosen ordinary graphs."""

import argparse
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys


HERE = Path(__file__).resolve().parent


def run_command(label, recipe, archive, work, execute):
    if 'proof' in recipe:
        print(label, recipe['proof'], flush=True)
        return

    def resolve(arg):
        if arg.startswith('@archive/'):
            return str(archive / arg.removeprefix('@archive/'))
        if arg.startswith('@work/'):
            return str(work / arg.removeprefix('@work/'))
        return arg

    script = archive / recipe['source']
    if execute and not script.is_file():
        raise FileNotFoundError(script)
    command = [sys.executable, '-B', str(script), *map(resolve, recipe['args'])]
    print(label, shlex.join(command), flush=True)
    if execute:
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
        subprocess.run(command, cwd=archive, env=env, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='restored directory containing astra_max_plane')
    parser.add_argument('work', type=Path, help='scratch directory for native outputs')
    parser.add_argument('graphs', type=int, nargs='*', help='select graph masks in the ordinary order')
    parser.add_argument('--run', action='store_true', help='execute the printed native commands')
    args = parser.parse_args()
    manifest = json.loads((HERE / 'ordinary_recipes.json').read_text())
    wanted = set(args.graphs)
    available = {entry['graph'] for entry in manifest['recipes']}
    if not wanted <= available or len(wanted) != len(args.graphs):
        parser.error('select distinct masks listed in ordinary_order.json')
    archive, work = args.archive.resolve(), args.work.resolve()
    gate = manifest['wedge_gate']
    for recipe in manifest['recipes']:
        if not wanted and recipe['step'] == gate['after_step'] + 1:
            run_command('WEDGE GATE', gate, archive, work, args.run)
        if not wanted or recipe['graph'] in wanted:
            run_command(str(recipe['graph']), recipe, archive, work, args.run)


if __name__ == '__main__':
    main()
