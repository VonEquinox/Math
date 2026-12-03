#!/usr/bin/env python3
"""Check the seven-dimensional graph scope, dependency order, and wedge inputs."""

import argparse
from collections import Counter
import csv
import gzip
from graphlib import TopologicalSorter
from hashlib import sha256
from itertools import combinations, permutations
import json
from pathlib import Path
import re


HERE = Path(__file__).resolve().parent
EDGES = tuple(combinations(range(8), 2))
EDGE_INDEX = {edge: i for i, edge in enumerate(EDGES)}
POINTS = (1 << 128) - 2
LABELLED_COUNTS = (1, 28, 378, 3220, 18865, 77280, 214480, 369520, 328440, 104160, 5040)
ORBIT_COUNTS = (1, 1, 2, 4, 8, 15, 26, 32, 18, 6, 1)
CUTS = {
    edge: sum(1 << side for side in range(1, 128) if ((side >> edge[0]) ^ (side >> edge[1])) & 1)
    for edge in EDGES
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def json_data(name):
    return json.loads((HERE / name).read_text())


def table(name):
    with (HERE / name).open(newline='') as source:
        return list(csv.DictReader(source, delimiter='\t'))


def labels(mask):
    return tuple(i for i in range(28) if mask >> i & 1)


def edge_mask(edges):
    return sum(1 << EDGE_INDEX[tuple(sorted(edge))] for edge in edges)


def labelled_graph_counts():
    """Enumerate sorted edge sets, forbidding a new three- or four-cycle."""
    counts = [0] * (len(LABELLED_COUNTS) + 1)
    adjacency = [0] * 8

    def visit(start, size):
        counts[size] += 1
        if size == 11:
            return
        for j in range(start, 28):
            a, b = EDGES[j]
            left, right = adjacency[a], adjacency[b]
            if left & right:
                continue
            rest = left
            while rest:
                bit = rest & -rest
                if adjacency[bit.bit_length() - 1] & right:
                    break
                rest ^= bit
            if rest:
                continue
            adjacency[a] |= 1 << b
            adjacency[b] |= 1 << a
            visit(j + 1, size + 1)
            adjacency[a] = left
            adjacency[b] = right

    visit(0, 0)
    require(counts[-1] == 0, 'found an eleven-edge graph of girth at least five')
    return tuple(counts[:-1])


def valid_graph(mask):
    if mask < 0 or mask >= 1 << 28:
        return False
    presence = set(EDGES[j] for j in labels(mask))
    neighbours = [set() for _ in range(8)]
    for a, b in presence:
        neighbours[a].add(b)
        neighbours[b].add(a)
    for a, b in EDGES:
        common = neighbours[a] & neighbours[b]
        if len(common) > 1 or ((a, b) in presence and common):
            return False
    return True


def quotient_graph(graph, merge_edges):
    blocks = list(range(8))
    for a, b in merge_edges:
        old = blocks[b]
        new = blocks[a]
        blocks = [new if block == old else block for block in blocks]
    quotient = []
    for j in labels(graph):
        a, b = EDGES[j]
        if blocks[a] != blocks[b]:
            quotient.append(tuple(sorted((blocks[a], blocks[b]))))
    return quotient


def graph_scope():
    atlas = {}
    for line in (HERE / 'frozen_atlas83.tsv').read_text().splitlines():
        mask, cuts, _ = map(int, line.split())
        require(mask not in atlas and mask.bit_count() == cuts, f'invalid atlas row {line}')
        atlas[mask] = cuts
    require(Counter(atlas.values()) == {5: 15, 6: 26, 7: 28, 8: 14}, 'wrong 83-graph atlas scope')
    registry = table('seven19_registry83_frozen0.tsv')
    require(len(registry) == len(atlas), 'wrong registry size')
    require({int(row['edge_mask']): int(row['true_cuts']) for row in registry} == atlas,
            'atlas and registry disagree')
    for row in registry:
        status = 'pre-closed' if int(row['true_cuts']) == 5 else 'closed'
        require(row['status'] == status and row['complete_evidence'] and row['last_assertion'],
                f'incomplete historical registry entry {row["edge_mask"]}')
    all_graphs = atlas.copy()
    separate = table('separate_graphs.tsv')
    require(Counter(row['section'] for row in separate) == {
        'three-cut': 4, 'four-cut': 8, 'seven-cut-star': 4, 'eight-cut-separate': 4, 'nine-ten-cut': 7,
    }, 'wrong count in a separate proof class')
    for row in separate:
        mask, cuts = int(row['mask']), int(row['cuts'])
        require(mask not in all_graphs and mask.bit_count() == cuts, f'invalid separate graph {mask}')
        if row['section'] == 'seven-cut-star':
            quotient = quotient_graph(mask, [(6, 7)])
            degrees = Counter(v for edge in quotient for v in edge)
            require(cuts == 7 and len(set(quotient)) == 6 and sorted(degrees.values()) == [1] * 6 + [6],
                    f'{mask} does not have the stated six-leaf quotient')
        all_graphs[mask] = cuts
    require(Counter(all_graphs.values()) == {p: ORBIT_COUNTS[p] for p in range(3, 11)},
            'wrong number of representatives by cut count')
    require(all(valid_graph(mask) for mask in all_graphs), 'a representative has a short cycle')
    relabellings = tuple(permutations(range(8)))
    images = tuple(tuple(1 << EDGE_INDEX[tuple(sorted((p[a], p[b])))] for a, b in EDGES)
                   for p in relabellings)
    represented = {p: {} for p in range(3, 11)}
    automorphisms = {}
    for mask, p in all_graphs.items():
        support = labels(mask)
        orbit = set()
        aut = []
        for permutation, image in zip(relabellings, images):
            result = sum(image[j] for j in support)
            orbit.add(result)
            if result == mask:
                aut.append(permutation)
        require(len(orbit) * len(aut) == len(relabellings), f'orbit size failed at {mask}')
        require(not represented[p].keys() & orbit, f'duplicate orbit at {mask}')
        represented[p].update(dict.fromkeys(orbit, mask))
        automorphisms[mask] = aut
    counts = labelled_graph_counts()
    require(counts == LABELLED_COUNTS, f'wrong independent labelled counts: {counts}')
    for p, orbit_map in represented.items():
        require(len(orbit_map) == counts[p], f'graph omission at {p} cuts')
    print(f'PASS {len(atlas)} registered and {len(all_graphs) - len(atlas)} separate graph orbits')
    print('PASS labelled counts by 0–10 cuts:', *counts)
    return atlas, represented, automorphisms


def manuscript_rows(label):
    source = (HERE.parent / 'graph-details.tex').read_text()
    return source.split(r'\label{' + label + '}', 1)[1].split(r'\end{longtable}', 1)[0].splitlines()


def check_order(atlas, provenance, recipes):
    order = json_data('ordinary_order.json')
    dag = json_data('seven19_proof_dag.json')['nodes']
    dependencies = {name: set(node['deps']) for name, node in dag.items()}
    require(all(deps <= dependencies.keys() for deps in dependencies.values()), 'unknown proof dependency')
    schedule = tuple(TopologicalSorter(dependencies).static_order())
    transitive = {}
    for name in schedule:
        transitive[name] = dependencies[name].union(*(transitive[d] for d in dependencies[name]))
    for earlier, later in (('first31_of_68', 'no_wedges_remaining'),
                           ('no_wedges_remaining', 'last_eight_two_slices'),
                           ('highcuts_9_10', 'last_eight_two_slices'),
                           ('last_eight_two_slices', 'final_ten_real_6_7'),
                           ('original_upper_witness', 'final_f7_7')):
        require(earlier in transitive[later], f'missing dependency {earlier} -> {later}')
    require(provenance['archive_revision'] == order['archive_revision'] == recipes['archive_revision'],
            'metadata uses different archive revisions')
    ordinary = order['ordinary']
    gate = order['wedge_after_step']
    require(gate == 31 and len(ordinary) == 68, 'wrong ordinary order or wedge gate')
    require(set(ordinary) == {g for g, c in atlas.items() if c >= 6}, 'ordinary order omits a graph')
    snapshots = order['snapshots']
    for snapshot, saved in snapshots.items():
        closed = saved['closed']
        require(len(closed) == len(set(closed)) and set(closed) <= set(ordinary), f'invalid {snapshot}')
        require(len(closed) + saved['remaining'] == 68, f'wrong remaining count in {snapshot}')
    folder = 'astra_max_plane/certificate_examples/seven19_promotion/'
    for path, length in (('frozen0.json', 68), ('frozen37.json', gate), ('frozen10.json', 58)):
        require(snapshots[folder + path]['closed'] == ordinary[:length], f'{path} is not its stated prefix')
    require(len(recipes['recipes']) == len(ordinary), 'wrong number of source recipes')
    require(recipes['wedge_gate']['after_step'] == gate, 'source recipe runs the wedge gate at the wrong step')
    for i, (mask, recipe) in enumerate(zip(ordinary, recipes['recipes']), 1):
        require((recipe['step'], recipe['graph']) == (i, mask), f'recipe out of sequence at step {i}')
        if 'snapshot' in recipe:
            require(set(snapshots[recipe['snapshot']]['closed']) <= set(ordinary[:i - 1]),
                    f'recipe at step {i} uses a graph that has not closed')
    last = order['last_eight']['mask']
    require(last == next(g for g in reversed(ordinary) if atlas[g] == 8), 'wrong last eight-cut mask')
    require(order['last_eight']['slices'] == ['exactly 7', 'at least 8'], 'wrong last-eight slices')
    tail = ((0, 1), (1, 7))
    require(last & edge_mask(tail) == edge_mask(tail), 'the last eight-cut graph is missing a tail edge')
    cycle = quotient_graph(last, tail)
    degrees = Counter(v for edge in cycle for v in edge)
    require(len(set(cycle)) == 6 and sorted(degrees.values()) == [2] * 6,
            'the selected double contraction does not give degree two at six labels')
    vertices = {cycle[0][0]}
    for _ in range(5):
        for a, b in cycle:
            if a in vertices or b in vertices:
                vertices.update((a, b))
    require(len(vertices) == 6, 'the selected double contraction does not give one six-cycle')
    require(order['final_ten'] == ordinary[-10:], 'wrong final ten graph order')
    for g in order['require_all_eight']:
        require(atlas[g] == 6 and g in ordinary[-10:] and ordinary.index(last) < ordinary.index(g),
                'a six-cut proof uses the eight-cut exclusion too early')
    require(set(order['require_all_eight']) == {211845632, 218400768}, 'wrong two dependent six-cut masks')
    printed = {}
    for line in manuscript_rows('tab:ordinary-order'):
        if re.match(r'^\d+ & ', line):
            digits = list(map(int, re.findall(r'\d+', line)))
            for step, graph in zip(digits[::2], digits[1::2]):
                require(step not in printed, f'duplicate article step {step}')
                printed[step] = graph
    require(printed == dict(enumerate(ordinary, 1)), 'article order differs from source manifest')
    print(f'PASS {len(dag)}-stage DAG, 68 individual recipes, wedge gate after 31, last-eight and final-ten order')
    return ordinary, gate


def wedge_mask(triple):
    a, b, c = triple
    return CUTS[tuple(sorted((a, b)))] & CUTS[tuple(sorted((a, c)))]


def fixed_fold_conflict(contexts, fixed):
    for e in contexts:
        diagonal = POINTS ^ CUTS[e]
        representatives = [i for i in range(8) if i != e[1]]
        cut_by_mask = {CUTS[f] & diagonal: f for f in combinations(representatives, 2)}
        counts = Counter(row & diagonal for row in fixed)
        if counts[0] > 1 or any(counts[m] > 1 for m in cut_by_mask):
            return True
        present = {cut_by_mask[m] for m in counts if m in cut_by_mask}
        if any(all(f in present for f in combinations(tri, 2)) for tri in combinations(representatives, 3)):
            return True
        for f in present:
            double = diagonal & (POINTS ^ CUTS[f])
            reps = [i for i in representatives if i != f[1]]
            counts2 = Counter(row & double for row in fixed)
            if counts2[0] > 2 or any(counts2[CUTS[z] & double] > 2 for z in combinations(reps, 2)):
                return True
    return False


def wedge_candidates(atlas, orbit_maps, automorphisms, ordinary, gate):
    candidates = set()
    unresolved = set(ordinary[gate:])
    wedges = {(a, b, c): wedge_mask((a, b, c)) for a in range(8)
              for b, c in combinations([i for i in range(8) if i != a], 2)}
    require(len(set(wedges.values())) == 168 and all(h.bit_count() == 32 for h in wedges.values()),
            'wrong physical wedge catalogue')
    for graph in unresolved:
        p = atlas[graph]
        if p not in (6, 7):
            continue
        fixed_edges = [EDGES[j] for j in labels(graph)]
        fixed_masks = [CUTS[e] for e in fixed_edges]
        for (a, b, c), wedge in wedges.items():
            new_edges = (tuple(sorted((a, b))), tuple(sorted((a, c))))
            promoted = [orbit_maps[p + 1].get(graph | edge_mask([e])) for e in new_edges]
            if any(mask not in unresolved for mask in promoted):
                continue
            if fixed_fold_conflict(set(fixed_edges) | set(new_edges), fixed_masks + [wedge]):
                continue
            representative = min(wedges[(perm[a], *sorted((perm[b], perm[c])))]
                                 for perm in automorphisms[graph])
            candidates.add((graph, representative))
    return candidates


def check_wedges(atlas, orbit_maps, automorphisms, ordinary, gate, archive):
    rows = table('wedge_roots.tsv')
    recorded = []
    with gzip.open(HERE / 'wedge_prices.jsonl.gz', 'rb') as source:
        data = list(source)
    require(len(rows) == len(data) == 214, 'wrong number of wedge price roots')
    for i, (row, raw) in enumerate(zip(rows, data), 1):
        graph, incidence = int(row['graph']), int(row['incidence'])
        triple = tuple(map(int, row['triple']))
        require(int(row['root']) == i and len(set(triple)) == 3 and triple[1] < triple[2], f'invalid wedge root {i}')
        require(wedge_mask(triple) == incidence, f'incidence mismatch at wedge {i}')
        raw = raw.rstrip(b'\n')
        require(sha256(raw).hexdigest() == row['sha256'], f'price data digest mismatch at wedge {i}')
        price = json.loads(raw)
        require(price['g'] == graph and tuple(map(int, price['H'])) == (incidence,), f'price assigned to wrong root {i}')
        require(len(price['y']) == 127 and all(type(y) is int and y >= 0 for y in price['y']),
                f'invalid point prices at wedge {i}')
        if archive is not None:
            original = archive / 'astra_max_plane/certificate_examples/seven19_wedges37' / str(graph) / row['archive_name']
            require(original.read_bytes() == raw, f'archive wedge input differs at {i}')
        recorded.append((graph, incidence))
    require(len(set(recorded)) == len(recorded), 'duplicate wedge price roots')
    require(recorded == sorted(recorded, key=lambda pair: (atlas[pair[0]], *pair)), 'wrong wedge order')
    candidates = wedge_candidates(atlas, orbit_maps, automorphisms, ordinary, gate)
    require(set(recorded) == candidates, 'price roots differ from the independent geometric enumeration')
    printed = {}
    for line in manuscript_rows('tab:wedge-order'):
        row = re.match(r'^(\d+) & (\d+)(?:--(\d+))? & ([\d, ]+)\\\\', line)
        if row is None:
            continue
        graph, start, end = int(row[1]), int(row[2]), int(row[3] or row[2])
        triples = re.findall(r'\b\d{3}\b', row[4])
        require(len(triples) == end - start + 1, f'wrong number of printed wedges at graph {graph}')
        for index, triple in enumerate(triples, start):
            require(index not in printed, f'printed wedge root {index} repeated')
            printed[index] = (graph, triple)
    require(printed == {int(row['root']): (int(row['graph']), row['triple']) for row in rows},
            'article wedge table differs from source manifest')
    print(f'PASS {len(candidates)} independently regenerated wedge roots match the article and stored price inputs')


def check_archive(archive, recipes):
    if archive is None:
        return
    for relative, record in recipes['inputs'].items():
        path = archive / relative
        if record['type'] == 'directory':
            require(path.is_dir(), f'archive directory missing: {relative}')
        else:
            require(path.is_file(), f'archive file missing: {relative}')
            require(sha256(path.read_bytes()).hexdigest() == record['sha256'], f'archive file differs: {relative}')
    print(f'PASS {len(recipes["inputs"])} direct source-recipe paths in the restored archive')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive-root', type=Path, help='also verify source paths and archived wedge bytes')
    args = parser.parse_args()
    provenance = json_data('archive_provenance.json')
    for name, record in provenance['inputs'].items():
        require(sha256((HERE / name).read_bytes()).hexdigest() == record['sha256'], f'{name} differs from archive digest')
    recipes = json_data('ordinary_recipes.json')
    atlas, represented, automorphisms = graph_scope()
    ordinary, gate = check_order(atlas, provenance, recipes)
    check_wedges(atlas, represented, automorphisms, ordinary, gate, args.archive_root)
    check_archive(args.archive_root, recipes)
    print('Scope, dependencies, and stored input checks complete. Terminal price replay uses the native sources.')


if __name__ == '__main__':
    main()
