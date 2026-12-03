#!/usr/bin/env python3
"""Regenerate the six-dimensional actual-cut bound from native source."""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys


REPOSITORY = Path(__file__).resolve().parents[3]
CUBE_SOURCE = REPOSITORY / 'research/open-problems-2026-11/cube6/astra_cube6'


def stage_sources(archive, directory):
    names = {
        'astra_max_plane': ('six18_truecut_replay.py', 'six18_cut_bands.py', 'six18_wedge5.py',
                           'six18_wedge6.py', 'six18_wedge6_native.py'),
        'astra_cube6/small': ('enumerate_maximal.cpp', 'classes.txt', 'edge4_orbits.cpp',
                             'edge4_congruences.py', 'edge5_orbits.cpp', 'edge5_excess.cpp',
                             'five_terminal_independent.py'),
        'astra_cube6/small8proof': ('catalog.cpp',),
    }
    for folder, files in names.items():
        destination = directory / folder
        destination.mkdir(parents=True)
        for name in files:
            source = archive / folder / name
            if not source.is_file() and folder.startswith('astra_cube6/'):
                source = CUBE_SOURCE / folder.removeprefix('astra_cube6/') / name
            shutil.copyfile(source, destination / name)
    return directory / 'astra_max_plane'


def run(command, path, env, log=None):
    if log is None:
        subprocess.run(command, cwd=path, env=env, check=True)
    else:
        with log.open('x') as output:
            subprocess.run(command, cwd=path, env=env, stdout=output, check=True)


def terminal(engine, input_path, output_path, spectra, env):
    log = output_path.with_suffix('.log')
    run([engine, input_path, output_path, '6'], input_path.parent, env, log)
    expected = fr'^TOTAL {spectra} strata with exact nonnegative excess 0, labeled spectra 0,'
    if output_path.stat().st_size or not re.search(expected, log.read_text(), re.MULTILINE):
        raise RuntimeError(f'incomplete integer terminal test: {log}')
    print(log.read_text().splitlines()[-1], flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path, help='directory restored by the seven-dimensional archive tool')
    parser.add_argument('work', type=Path, help='fresh scratch directory for this replay')
    parser.add_argument('--through-five', action='store_true', help='run the short 0–5 actual-cut proof')
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error('the scratch directory must be empty')

    scripts = stage_sources(args.archive.resolve(), work / 'source')
    output = work / 'generated'
    python = [sys.executable, '-B']
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    run([*python, scripts / 'six18_truecut_replay.py', output], work, env)
    if args.through_five:
        return

    wedge_output = output / 'six-wedge'
    run([*python, scripts / 'six18_cut_bands.py', '6', output / 'wedge-frequencies.json'], output, env)
    run([*python, scripts / 'six18_wedge6_native.py', wedge_output, output / 'nonedge.bin'], output, env)
    terminal(output / 'edge5_excess', wedge_output / 'all.in', wedge_output / 'compatible.txt', 18, env)

    front = output / 'six-regenerated.in'
    run([output / 'edge5_orbits', '6', front], output, env, output / 'six-front.log')
    with front.open() as source:
        count = sum(1 for _ in source)
    if count != 4271:
        raise RuntimeError(f'expected 4271 regenerated spectra, got {count}')
    terminal(output / 'edge5_excess', front, output / 'six-compatible.txt', 4271, env)
    print('PASS at least seven actual cuts in every six-dimensional eighteen-plane sevenfold cover.')


if __name__ == '__main__':
    main()
