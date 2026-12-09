#!/usr/bin/env python3
"""Finite raw-input checks. Run python3 verify.py [--quick] [--output PATH]."""
import argparse
import itertools
import json
import random
import time
from collections import Counter, defaultdict, deque
from functools import lru_cache
from pathlib import Path

cache = lru_cache(maxsize=None)


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def pair(a, b):
    return (a, b) if a < b else (b, a)


def edges(graph):
    return [(v, w) for v, ns in enumerate(graph) for w in sorted(ns) if v < w]


def link(graph, v, w):
    graph[v].add(w)
    graph[w].add(v)


def graph_from_edges(count, links):
    graph = [set() for _ in range(count)]
    for v, w in links:
        link(graph, v, w)
    return graph


def components(graph):
    seen = set()
    parts = []
    for v in range(len(graph)):
        if v in seen:
            continue
        part = {v}
        stack = [v]
        while stack:
            new = graph[stack.pop()] - part
            part.update(new)
            stack.extend(new)
        seen.update(part)
        parts.append(part)
    return parts


def cartesian(factors):
    points = list(itertools.product(*(range(len(f)) for f in factors)))
    ix = {p: j for j, p in enumerate(points)}
    graph = [set() for p in points]
    for v, p in enumerate(points):
        for i, f in enumerate(factors):
            for b in f[p[i]]:
                graph[v].add(ix[p[:i] + (b,) + p[i + 1:]])
    return graph


def clique(q):
    return [set(range(q)) - {j} for j in range(q)]


def cube(n):
    return [{v ^ (1 << i) for i in range(n)} for v in range(1 << n)]


def folded(m):
    graph = cube(m - 1)
    for v in range(len(graph)):
        link(graph, v, v ^ (len(graph) - 1))
    return graph


def parity(word):
    return bin(word).count('1') % 2


def shuffle_graph(graph, rng):
    names = list(range(len(graph)))
    rng.shuffle(names)
    raw = [None] * len(names)
    for v, ns in enumerate(graph):
        raw[names[v]] = {names[w] for w in ns}
    return raw, names


def binary_fixture(base, kind, twists, rng, classes=None):
    """Only this side of the relabeling boundary sees the generating twists."""
    graph, colors, port = [], [], {}

    def atom(color):
        graph.append(set())
        colors.append(color)
        return len(graph) - 1

    for u, v in edges(base):
        for a, b in ((u, v), (v, u)) if kind == 'half' else ((u, v),):
            color = (1, classes[a], classes[b]) if classes else None
            port[a, b] = (atom(color), atom(color))
        if kind == 'half':
            g = int((u, v) in twists)
            for j in (0, 1):
                link(graph, port[u, v][j], port[v, u][j ^ g])
        else:
            port[v, u] = port[u, v]
            link(graph, *port[u, v])
    for v, ns in enumerate(base):
        ns = sorted(ns)
        for word in range(1 << len(ns)):
            if parity(word) == (kind == 'pago' and v in twists):
                a = atom((0, classes[v]) if classes else None)
                for i, w in enumerate(ns):
                    link(graph, a, port[v, w][(word >> i) & 1])
    raw, names = shuffle_graph(graph, rng)
    if classes is None:
        return raw
    return raw, {names[i]: c for i, c in enumerate(colors)}


def six_edge(graph, x, y):
    """Is there a simple return path of length five avoiding xy?"""
    for a in graph[x] - {y}:
        for b in graph[a] - {x, y}:
            for d in graph[y] - {x, a, b}:
                if (graph[b] & graph[d]) - {x, y, a, b, d}:
                    return True
    return False


class BinaryData:
    def __init__(self, incidence, tokens, local):
        # Each local dictionary is keyed by decoded edge fibre, not by a direction.
        self.base = [set() for _ in local]
        self.tokens = {}
        fibre_edge = {}
        for f, (u, v) in incidence.items():
            link(self.base, u, v)
            e = pair(u, v)
            self.tokens[e] = tokens[f]
            fibre_edge[f] = e
        self.ns = [sorted(ns) for ns in self.base]
        self.rows = []
        for v, group in enumerate(local):
            positions = {w: i for i, w in enumerate(self.ns[v])}
            rows = {}
            for a, selection in group.items():
                word = 0
                for f, token in selection.items():
                    u, w = fibre_edge[f]
                    neighbor = w if v == u else u
                    word |= tokens[f].index(token) << positions[neighbor]
                rows[a] = word
            check(len(set(rows.values())) == len(rows) == 1 << (len(positions) - 1),
                  'incomplete decoded row family')
            self.rows.append(rows)


def decode_binary(raw, kind):
    if kind == 'pago':
        # On bases of minimum degree two each incident port has greater degree.
        middle = {a for a, ns in enumerate(raw) if all(len(raw[b]) > len(ns) for b in ns)}
        port = set(range(len(raw))) - middle
        fibre = {p: pair(p, next(iter(raw[p] & port))) for p in port}
        groups = defaultdict(dict)
        for a in middle:
            selected = {fibre[p]: p for p in raw[a]}
            groups[frozenset(selected)][a] = selected
        incidence = defaultdict(list)
        for v, star in enumerate(groups):
            for f in star:
                incidence[f].append(v)
        return BinaryData(incidence, {f: f for f in incidence}, list(groups.values()))

    degrees = {len(ns) for ns in raw}
    if len(degrees) == 2 and min(degrees) >= 4 and max(degrees) == 1 + 2 ** (min(degrees) - 2):
        port = {p for p, ns in enumerate(raw) if len(ns) == max(degrees)}
        crossing = [pair(p, z) for p in port for z in raw[p] & port if p < z]
    else:
        crossing = [(p, z) for p, z in edges(raw) if not six_edge(raw, p, z)]
        port = {p for f in crossing for p in f}
    inner = [ns.copy() for ns in raw]
    for p, z in crossing:
        inner[p].remove(z)
        inner[z].remove(p)
    parts = components(inner)
    owner = {a: v for v, part in enumerate(parts) for a in part}
    tokens = defaultdict(list)
    token_at = {}
    for p, z in crossing:
        f = pair(owner[p], owner[z])
        tokens[f].append((p, z))
        token_at[p] = token_at[z] = (f, (p, z))
    local = [{a: dict(token_at[p] for p in raw[a]) for a in part - port} for part in parts]
    return BinaryData({f: f for f in tokens}, {f: tuple(ts) for f, ts in tokens.items()}, local)


class Partition:
    def __init__(self, keys):
        self.parent = {k: k for k in keys}

    def root(self, k):
        while self.parent[k] != k:
            self.parent[k] = self.parent[self.parent[k]]
            k = self.parent[k]
        return k

    def join(self, a, b):
        self.parent[self.root(a)] = self.root(b)

    def classes(self):
        groups = defaultdict(set)
        for k in self.parent:
            groups[self.root(k)].add(k)
        return list(groups.values())


def opposite_classes(graph):
    eq = Partition(edges(graph))
    for v, ns in enumerate(graph):
        for u, w in itertools.combinations(ns, 2):
            for z in (graph[u] & graph[w]) - {v}:
                eq.join(pair(v, u), pair(w, z))
                eq.join(pair(v, w), pair(u, z))
    return eq.classes()


def feder(graph):
    dist = []
    for v in range(len(graph)):
        d = {v: 0}
        todo = deque([v])
        while todo:
            a = todo.popleft()
            for b in graph[a] - d.keys():
                d[b] = d[a] + 1
                todo.append(b)
        dist.append(d)
    es = edges(graph)
    eq = Partition(es)
    for (a, b), (c, d) in itertools.combinations(es, 2):
        if dist[a][c] + dist[b][d] != dist[a][d] + dist[b][c]:
            eq.join((a, b), (c, d))
    for v, ns in enumerate(graph):
        for u, w in itertools.combinations(ns, 2):
            if graph[u] & graph[w] == {v}:
                eq.join(pair(u, v), pair(v, w))
    return eq.classes()


def coordinates(graph, directions):
    columns, sizes = [], []
    for removed in directions:
        parts = components(graph_from_edges(len(graph), set(edges(graph)) - removed))
        columns.append({v: j for j, block in enumerate(parts) for v in block})
        sizes.append(len(parts))
    points = {tuple(c[v] for c in columns): v for v in range(len(graph))}
    check(len(points) == len(graph) == product(sizes), 'Cartesian coordinate bijection')
    return tuple(sizes), points


def product(values):
    result = 1
    for value in values:
        result *= value
    return result


@cache
def bits(mask):
    return tuple(i for i in range(mask.bit_length()) if mask & (1 << i))


@cache
def cuts_of_mask(mask):
    sub = (mask - 1) & mask
    result = []
    while sub:
        if sub & (mask & -mask):
            local = sum(1 << i for i, j in enumerate(bits(mask)) if sub & (1 << j))
            result.append((local, sub, mask ^ sub))
        sub = (sub - 1) & mask
    return tuple(reversed(result))


def replace(values, i, v):
    return values[:i] + (v,) + values[i + 1:]


def restricted_offset(shape, axis, side, other_axis, other, q):
    """Join two nonempty quarters within a child, or pass its only quarter."""
    child = replace(shape, axis, len(bits(side)))
    if other_axis == axis:
        other = sum(1 << j for j, k in enumerate(bits(side)) if other & (1 << k))
    full = (1 << child[other_axis]) - 1
    if other in (0, full):
        return 0
    if not (other & 1):
        other ^= full
    return join_offset(child, other_axis, other, q)


@cache
def join_offset(shape, axis, cut, q):
    """Four-quarter alignment of cyclic sum matchings in serialized charts.

    Zero quarter states supply a witness. Translating one nonempty quarter
    generates all q compatibility pairs. No edge labels enter this table.
    """
    ref = next(i for i, size in enumerate(shape) if size > 1)
    root_shift = (sum(s * s for s in shape) + ref + 1) % q
    if (axis, cut) == (ref, 1):
        return root_shift
    entire_ref, entire_axis = (1 << shape[ref]) - 1, (1 << shape[axis]) - 1
    ref_sum = sum(restricted_offset(shape, ref, side, axis, cut, q)
                  for side in (1, entire_ref ^ 1))
    cut_sum = sum(restricted_offset(shape, axis, side, ref, 1, q)
                  for side in (cut, entire_axis ^ cut))
    return (root_shift + ref_sum - cut_sum) % q


@cache
def face_plan(n, q):
    levels = []
    for k in range(1, n + 1):
        faces = []
        for free in range(1, 1 << n):
            dirs = bits(free)
            if len(dirs) != k:
                continue
            ext = tuple(i for i in range(n) if i not in dirs)
            shape = tuple(2 if i in dirs else 1 for i in range(n))
            for anchor in range(1 << n):
                if anchor & free:
                    continue
                splits = []
                for i in dirs:
                    left = (free ^ (1 << i), anchor)
                    right = (left[0], anchor ^ (1 << i))
                    pos = sum(r < i for r in ext)
                    splits.append((i, pos, left, right, join_offset(shape, i, 1, q)))
                faces.append(((free, anchor), ext, splits))
        levels.append(faces)
    return levels


@cache
def valid_join(q, pos, seam, offset, left, right):
    buckets = defaultdict(list)
    for b in right:
        buckets[b[pos]].append(b[:pos] + b[pos + 1:])
    result = set()
    for a in left:
        outside = a[:pos] + a[pos + 1:]
        for b in buckets[(seam - a[pos]) % q]:
            result.add(tuple((x + y + offset) % q for x, y in zip(outside, b)))
    return frozenset(result)


def face_solve(n, q, rows, seams):
    """D_dir join maps, lifted anti-pairings B, and actual Valid relations."""
    valid = {(0, v): r for v, r in enumerate(rows)}
    boundary = {(0, v): s for v, s in enumerate(seams)}
    answers = set()
    for faces in face_plan(n, q):
        for face, ext, splits in faces:
            lifted, table = None, None
            for i, pos, a, b, shift in splits:
                sa, sb = boundary[a], boundary[b]
                seam = sa[pos]
                check(seam == sb[pos], 'seam anti-bijection inverse')
                next_seams = tuple((x + y + 2 * shift) % q for j, (x, y)
                                   in enumerate(zip(sa, sb)) if j != pos)
                check(lifted is None or next_seams == lifted, 'lifted seam split')
                lifted = next_seams
                if not ext:
                    (av,), = valid[a]
                    (bv,), = valid[b]
                    answers.add((seam - av - bv) % q)
                else:
                    current = valid_join(q, pos, seam, shift, valid[a], valid[b])
                    check(table is None or current == table, 'Valid split disagreement')
                    table = current
            if ext:
                check(len(table) == q ** (len(ext) - 1), 'Valid hyperplane size')
                valid[face], boundary[face] = table, lifted
    check(len(answers) == 1, 'top charge depends on cut')
    return answers.pop()


def cube_points(base):
    sizes, points = coordinates(base, opposite_classes(base))
    check(all(s == 2 for s in sizes), 'cube direction')
    return len(sizes), [points[tuple((v >> i) & 1 for i in range(len(sizes)))]
                        for v in range(len(base))]


def binary_cube(raw, kind):
    if kind == 'pago' and len(raw) == 4:
        return int(max(map(len, raw)) == 2)
    if kind == 'half' and len(raw) in (6, 24):
        lengths = sorted(map(len, components(raw)))
        if len(raw) == 6:
            check(lengths in ([2, 4], [3, 3]), 'half H1')
            return int(lengths == [3, 3])
        check(lengths in ([12, 12], [24]), 'half H2')
        return int(len(lengths) == 1)
    data = decode_binary(raw, kind)
    n, vs = cube_points(data.base)
    rows = []
    for a, v in enumerate(vs):
        perm = [data.ns[v].index(vs[a ^ (1 << r)]) for r in range(n)]
        rows.append(frozenset(tuple((w >> i) & 1 for i in perm)
                              for w in data.rows[v].values()))
    return face_solve(n, 2, rows, [(0,) * n] * len(vs))


class BoxPlan:
    """All boxes in a recovered coordinate shape. Rectangles use two box IDs."""
    def __init__(self, sizes):
        masks = list(itertools.product(*(range(1, 1 << s) for s in sizes)))
        masks.sort(key=lambda box: sum(len(bits(m)) for m in box))
        ids = {box: i for i, box in enumerate(masks)}
        self.shape = [tuple(len(bits(m)) for m in box) for box in masks]
        self.top = ids[tuple((1 << s) - 1 for s in sizes)]
        self.single = {}
        self.cuts = []
        self.row_steps, self.total_steps = [], []
        ones = (1,) * len(sizes)
        for k, box in enumerate(masks):
            cuts = [(i, norm, ids[replace(box, i, a)], ids[replace(box, i, b)])
                    for i, m in enumerate(box) for norm, a, b in cuts_of_mask(m)]
            if not cuts:
                self.single[k] = tuple(bits(m)[0] for m in box)
            self.cuts.append(cuts)
            shape = self.shape[k]
            self.row_steps.append([(a, b, join_offset(ones + shape, len(sizes) + i, p, 2))
                                   for i, p, a, b in cuts])
            self.total_steps.append([(a, b, join_offset(shape + sizes, i, p, 2))
                                     for i, p, a, b in cuts])
        self.dim = len(sizes)


box_plan = cache(BoxPlan)


def rectangle_solve(data, geometry):
    sizes, points = geometry
    plan = box_plan(sizes)
    verts = {k: points[p] for k, p in plan.single.items()}
    count = len(plan.shape)

    def gauge(v, w):
        # Independent charts for oppositely tagged occurrences of a token.
        return int(v > w and (v + 2 * w) % 3 != 1)

    total = [None] * count
    for leaf, v in verts.items():
        words = list(data.rows[v].values())
        all_rows = (1 << len(words)) - 1
        columns = {w: sum(((word >> j) & 1) << r for r, word in enumerate(words))
                   for j, w in enumerate(data.ns[v])}
        vals = [None] * count
        for k, steps in enumerate(plan.row_steps):
            if steps:
                candidates = {vals[a] ^ vals[b] ^ (all_rows if z else 0) for a, b, z in steps}
                check(len(candidates) == 1, 'rectangle row cut')
                vals[k] = candidates.pop()
            else:
                w = verts[k]
                vals[k] = columns.get(w, 0) ^ (all_rows if gauge(v, w) else 0)
        result = vals[plan.top]
        check(result in (0, all_rows), 'different row totals at one vertex')
        total[leaf] = int(result != 0)
    for k, steps in enumerate(plan.total_steps):
        if steps:
            candidates = {total[a] ^ total[b] ^ z for a, b, z in steps}
            check(len(candidates) == 1, 'gadget column cut')
            total[k] = candidates.pop()

    @cache
    def transpose(u, w):
        # An affine bijection between the two rectangle torsors; store its shift.
        if not plan.cuts[u] and not plan.cuts[w]:
            v, z = verts[u], verts[w]
            return gauge(v, z) ^ gauge(z, v)
        if not plan.cuts[u]:
            return transpose(w, u)  # the inverse binary translation is itself
        i, norm, a, b = plan.cuts[u][0]
        direct = join_offset(plan.shape[u] + plan.shape[w], i, norm, 2)
        reverse = join_offset(plan.shape[w] + plan.shape[u], plan.dim + i, norm, 2)
        return transpose(a, w) ^ transpose(b, w) ^ direct ^ reverse

    diagonal = [None] * count
    for u, cuts in enumerate(plan.cuts):
        if not cuts:
            v = verts[u]
            diagonal[u] = gauge(v, v)
            continue
        candidates = set()
        for i, norm, a, b in cuts:
            s = plan.shape[u]
            upper = join_offset(plan.shape[a] + s, plan.dim + i, norm, 2)
            lower = join_offset(plan.shape[b] + s, plan.dim + i, norm, 2)
            last = join_offset(s + s, i, norm, 2)
            ab = transpose(a, b)
            check(ab == transpose(b, a), 'transpose inverse')
            for state in (0, 1):
                row_a = diagonal[a] ^ state ^ upper
                row_b = (state ^ ab) ^ diagonal[b] ^ lower
                candidates.add(row_a ^ row_b ^ last)
        check(len(candidates) == 1, 'opposite-incidence diagonal cut or off-diagonal choice')
        diagonal[u] = candidates.pop()
    transpose.cache_clear()
    return total[plan.top] ^ diagonal[plan.top]


def folded_coordinates(base):
    m = len(base[0])
    es = set(edges(base))
    if len(base) == 2:
        yield coordinates(base, [es])
        return
    if m in (3, 4):
        # All perfect matchings; their complements are C4 and the 3-cube.
        def match(vertices):
            if not vertices:
                yield set()
                return
            a = min(vertices)
            for b in base[a] & vertices:
                for rest in match(vertices - {a, b}):
                    yield rest | {pair(a, b)}
        omissions = list(match(set(range(len(base)))))
    else:
        omissions = opposite_classes(base)
    check(len(omissions) == {3: 3, 4: 24}.get(m, m), 'folded chart count')
    for omitted in omissions:
        spanning = graph_from_edges(len(base), es - omitted)
        geom = coordinates(spanning, opposite_classes(spanning))
        check(geom[0] == (2,) * (m - 1), 'spanning cube of folded graph')
        yield geom


def cyclic_fixture(base, q, twist, rng):
    """A single universe and three raw binary relations I, C, E0."""
    ports, incidence, successor, crossing = {}, [], [], []
    count = 0
    for v, ns in enumerate(base):
        for w in sorted(ns):
            cycle = tuple(range(count, count + q))
            count += q
            ports[v, w] = cycle
            successor.extend(zip(cycle, cycle[1:] + cycle[:1]))
    for v, ns in enumerate(base):
        ns = sorted(ns)
        for prefix in itertools.product(range(q), repeat=len(ns) - 1):
            row = prefix + ((-sum(prefix)) % q,)
            incidence.extend((count, ports[v, w][a]) for w, a in zip(ns, row))
            count += 1
    for v, w in edges(base):
        g = twist.get((v, w), 0)
        for i in range(q):
            a, b = ports[v, w][i], ports[w, v][(g - i) % q]
            crossing.extend(((a, b), (b, a)))
    names = list(range(count))
    rng.shuffle(names)
    def perm(rel):
        return frozenset((names[x], names[y]) for x, y in rel)
    return count, perm(incidence), perm(successor), perm(crossing)


def cyclic_solve(raw):
    count, incidence, successor, crossing = raw
    succ = dict(successor)
    eq = Partition(succ)
    for a, b in successor:
        eq.join(a, b)
    cycles = eq.classes()
    q, = {len(c) for c in cycles}
    cycle_of, label = {}, {}
    # Number each actually observed successor cycle for serial evaluation.
    for f, c in enumerate(cycles):
        a = min(c)
        for j in range(q):
            cycle_of[a], label[a] = f, j
            a = succ[a]
    selections = defaultdict(list)
    for row, port in incidence:
        selections[row].append(port)
    check(set(succ).isdisjoint(selections) and count == len(succ) + len(selections),
          'cyclic universe partition')
    stars = defaultdict(list)
    for row, ports in selections.items():
        stars[frozenset(cycle_of[p] for p in ports)].append(ports)
    owner = {f: v for v, star in enumerate(stars) for f in star}
    check(len(owner) == len(cycles), 'missing directed incidence cycle')
    base = [set() for _ in stars]
    neighbor, seam = {}, {}
    for a, b in crossing:
        f, h = cycle_of[a], cycle_of[b]
        u, v = owner[f], owner[h]
        neighbor[f] = v
        link(base, u, v)
        c = (label[a] + label[b]) % q
        check(seam.setdefault((u, v), c) == c, 'endpoint matching is not anti-equivariant')
    n, vs = cube_points(base)
    local = list(stars.values())
    rows, seams = [], []
    for x, v in enumerate(vs):
        ns = [vs[x ^ (1 << j)] for j in range(n)]
        rank = {w: i for i, w in enumerate(ns)}
        decoded = set()
        for ports in local[v]:
            row = [None] * n
            for p in ports:
                row[rank[neighbor[cycle_of[p]]]] = label[p]
            decoded.add(tuple(row))
        check(len(decoded) == q ** (n - 1), 'missing cyclic rows')
        rows.append(frozenset(decoded))
        seams.append(tuple(seam[v, w] for w in ns))
    return face_solve(n, q, rows, seams)


def ring_fixture(n, twists, rng):
    base = [set() for _ in range(n * n)]
    for a, b in itertools.combinations(range(n * n), 2):
        if (a // n - b // n) % n in (0, 1, n - 1):
            link(base, a, b)
    g = {e for i, e in enumerate(edges(base)) if i in twists}
    return binary_fixture(base, 'half', g, rng, [v // n for v in range(len(base))])


def padded_check(raw, colors, rng):
    """Materialize the PSS bipartite incidence graph, including every new row."""
    old = decode_binary(raw, 'half')
    class_of = []
    for rows in old.rows:
        color, = {colors[a] for a in rows}
        check(color[0] == 0, 'origin preorder on middle vertices')
        class_of.append(color[1])
    width = max(Counter(class_of).values())
    length = 1 << width
    m = len(old.base)
    pbase = [set() for _ in range(m * (length + 1))]
    for v, w in edges(old.base):
        link(pbase, v, w)
    for step in range(length):
        for v in range(m):
            link(pbase, step * m + v, (step + 1) * m + v)
    check(len(components(pbase)) == 1, 'padded connectivity')
    classes = Counter((step, c) for step in range(length + 1) for c in class_of)
    check((1 << max(classes.values())) <= len(pbase), 'logarithmic class width')
    check(all(len(pbase[v]) == len(old.base[v]) + 1 for v in range(m)), 'old degree')
    # Only edges in this graph are incidence edges (PSS, Section 3).
    g, ports = [], {}
    for e in edges(pbase):
        ports[e] = (len(g), len(g) + 1)
        g.extend((set(), set()))
    row_blocks = []
    before = 0
    for v, ns in enumerate(pbase):
        ns = sorted(ns)
        if v < m:
            original = set(old.rows[v].values())
            charges = {parity(w) for w in original}
            check(len(charges) == 1, 'old gadget parity')
            before ^= charges.pop()
            d = len(old.ns[v])
            check(ns[:-1] == old.ns[v], 'old port positions')
            comp = {word ^ (1 << j) for word in original for j in range(d)}
            check(not original & comp and len(original) == len(comp) == 1 << (d - 1),
                  'complementary one-port family')
            words = original | {(1 << d) | w for w in comp}
        else:
            check(len(ns) in (1, 2), 'private path degree')
            words = {w for w in range(1 << len(ns)) if parity(w) == 0}
        start = len(g)
        for word in words:
            a = len(g)
            g.append(set())
            for j, w in enumerate(ns):
                link(g, a, ports[pair(v, w)][(word >> j) & 1])
        row_blocks.append(range(start, len(g)))
    # Read the produced adjacency under a second, independent permutation.
    # The output interpretation supplies its edge fibres and gadget blocks.
    shuffled, ren = shuffle_graph(g, rng)
    chart = {}
    for ts in ports.values():
        flip = rng.randrange(2)
        for j, p in enumerate(ts):
            chart[ren[p]] = j ^ flip
    after = 0
    for block in row_blocks:
        charges = {sum(chart[p] for p in shuffled[ren[a]]) % 2 for a in block}
        check(len(charges) == 1, 'produced incidence rows have different parity')
        after ^= charges.pop()
    check(before == after, 'padding changed twist')
    return after, len(pbase), len(g)


def lift_generators(data, vs):
    """Actual automorphisms used only to accelerate exact WL pair counting."""
    n = len(vs).bit_length() - 1
    es = edges(data.base)
    tree = {vs[0]: None}
    order = [vs[0]]
    for v in order:
        for w in data.ns[v]:
            if w not in tree:
                tree[w] = v
                order.append(w)
    tree_edges = {pair(v, u) for v, u in tree.items() if u is not None}
    identity = list(range(len(vs)))
    perms = []
    for i in range(n):
        perms.append([vs[vs.index(v) ^ (1 << i)] for v in identity])
    for i in range(n - 1):
        p = []
        for v in identity:
            a = vs.index(v)
            if ((a >> i) ^ (a >> (i + 1))) & 1:
                a ^= 3 << i
            p.append(vs[a])
        perms.append(p)
    tasks = [(p, set()) for p in perms] + [(identity, {e}) for e in es if e not in tree_edges]
    charge = [parity(next(iter(r.values()))) for r in data.rows]
    lookup = [{word: a for a, word in rows.items()} for rows in data.rows]
    for perm, flips in tasks:
        rhs = [charge[v] ^ charge[perm[v]] for v in identity]
        for v, w in flips:
            rhs[v] ^= 1
            rhs[w] ^= 1
        for v in reversed(order[1:]):
            if rhs[v]:
                w = tree[v]
                flips.add(pair(v, w))
                rhs[w] ^= 1
        check(rhs[order[0]] == 0, 'automorphism lift parity')
        mapping = {}
        for e, ts in data.tokens.items():
            u, v = e
            target = data.tokens[pair(perm[u], perm[v])]
            for j, a in enumerate(ts):
                mapping[a] = target[j ^ int(e in flips)]
        for v, rows in enumerate(data.rows):
            for a, word in rows.items():
                new = 0
                for j, w in enumerate(data.ns[v]):
                    b = ((word >> j) & 1) ^ int(pair(v, w) in flips)
                    new |= b << data.ns[perm[v]].index(perm[w])
                mapping[a] = lookup[perm[v]][new]
        yield [mapping[i] for i in range(len(mapping))]


def hf_expansion(raw):
    """Literal unordered matchings, compatibility classes, torsor pairs and root."""
    data = decode_binary(raw, 'pago')
    n, vs = cube_points(data.base)
    members, table = [None] * len(raw), {}
    def hf(children):
        key = frozenset(children)
        if key not in table:
            table[key] = len(members)
            members.append(key)
        return table[key]

    states, pairs = {}, []
    for free in sorted(range(1, 1 << n), key=lambda m: len(bits(m))):
        for j in bits(free):
            other = free ^ (1 << j)
            shape = tuple(2 if other & (1 << i) else 1 for i in range(n))
            for v in range(1 << n):
                if v & free:
                    continue
                if not other:
                    pts = data.tokens[pair(vs[v], vs[v ^ (1 << j)])]
                else:
                    certificates = [[], []]
                    for i in bits(other):
                        small = free ^ (1 << i)
                        left, right = states[small, j, v], states[small, j, v ^ (1 << i)]
                        shift = join_offset(shape, i, 1, 2)
                        for s in range(2):
                            matching = hf(hf((left[k], right[k ^ s])) for k in (0, 1))
                            certificates[s ^ shift].append(matching)
                    pts = tuple(hf(c) for c in certificates)
                states[free, j, v] = pts
                pairs.append(hf(pts))
    root = hf(pairs)
    size = len(members)
    kinds = [0 if i < len(raw) else (2 if i == root else 1) for i in range(size)]
    rel = [dict() for _ in members]
    for a, b in edges(raw):
        rel[a][b] = rel[b][a] = 1
    for a, children in enumerate(members):
        for b in children or ():
            rel[a][b] = 2
            rel[b][a] = 3
    autos = []
    for p in lift_generators(data, vs):
        for children in members[len(raw):]:
            p.append(table[frozenset(p[c] for c in children)])
        check(all(kinds[a] == kinds[p[a]] and
                  {p[b]: t for b, t in row.items()} == rel[p[a]] for a, row in enumerate(rel)),
              'invalid WL acceleration automorphism')
        autos.append(p)
    return kinds, rel, autos


def orbital_representatives(size, autos):
    index = [-1] * (size * size)
    reps = []
    for seed in range(len(index)):
        if index[seed] >= 0:
            continue
        i = len(reps)
        reps.append(divmod(seed, size))
        index[seed] = i
        stack = [seed]
        while stack:
            a, b = divmod(stack.pop(), size)
            for p in autos:
                image = p[a] * size + p[b]
                if index[image] < 0:
                    index[image] = i
                    stack.append(image)
    return index, reps


def wl_countermodel(first, second):
    graphs = [hf_expansion(first), hf_expansion(second)]
    def refine(signatures):
        palette = {}
        return [[palette.setdefault(s, len(palette)) for s in row] for row in signatures]

    one = [g[0] for g in graphs]
    rounds1 = 0
    while True:
        new = refine([[(colors[a], tuple(sorted(Counter((t, colors[b]) for b, t in ns.items()).items())))
                       for a, ns in enumerate(rel)] for colors, (_, rel, _) in zip(one, graphs)])
        rounds1 += 1
        check(Counter(new[0]) == Counter(new[1]), '1-WL distinguishes the D expansion')
        if len(set(new[0])) == len(set(one[0])):
            break
        one = new

    os = [orbital_representatives(len(k), autos) for k, _, autos in graphs]
    colors = refine([[(k[a], k[b], a == b, rel[a].get(b, 0)) for a, b in reps]
                     for (k, rel, _), (_, reps) in zip(graphs, os)])
    rounds2 = 0
    while True:
        signatures = []
        hist = []
        for cc, (index, reps), (kinds, _, _) in zip(colors, os, graphs):
            n = len(kinds)
            full = [cc[i] for i in index]
            hist.append(Counter(full))
            sig = []
            for a, b in reps:
                vals = Counter((full[a * n + z], full[z * n + b]) for z in range(n))
                sig.append((full[a * n + b], tuple(sorted(vals.items()))))
            signatures.append(sig)
        check(hist[0] == hist[1], '2-WL distinguishes the D expansion')
        new = refine(signatures)
        rounds2 += 1
        # Include both structures in the palette stability test.
        if len(set(new[0] + new[1])) == len(set(colors[0] + colors[1])):
            break
        colors = new
    return dict(atoms_and_sets=len(graphs[0][0]), wl1_rounds=rounds1,
                wl2_rounds=rounds2, wl2_pair_colors=len(set(colors[0])))


def suite_one(rng, quick):
    counts = Counter()
    for n in ((1, 2, 3) if quick else (1, 2, 3, 4, 5)):
        base = cube(n)
        es = edges(base)
        if n >= 2:
            gray = [i ^ (i >> 1) for i in range(1 << n)]
            cycle = {v: pair(v, gray[(i + 1) % len(gray)]) for i, v in enumerate(gray)}
        for kind in ('pago', 'half'):
            def run(twists, label):
                raw = binary_fixture(base, kind, twists, rng)
                check(binary_cube(raw, kind) == len(twists) % 2, (kind, n, label, twists))
                counts['%s_H%d_%s' % (kind, n, label)] += 1
                return raw
            if n == 1:
                universe = range(2) if kind == 'pago' else es
                for mask in range(1 << len(universe)):
                    run({k for j, k in enumerate(universe) if mask >> j & 1}, 'all')
            elif n <= 3:
                masks = (0, 1) if quick else range(1 << len(base))
                for mask in masks:
                    chosen = {v for v in range(len(base)) if mask >> v & 1}
                    run(chosen if kind == 'pago' else {cycle[v] for v in chosen}, 'vertex_masks')
                if n == 3 and kind == 'half' and not quick:
                    for e in es:
                        run({e}, 'single_edge')
            else:
                if kind == 'pago':
                    for v in range(len(base)):
                        run({v}, 'single_vertex')
                    for e in es:
                        run(set(e), 'two_ends_of_edge')
                else:
                    for e in es:
                        run({e}, 'single_edge')
                population = list(range(len(base))) if kind == 'pago' else es
                for _ in range(6):
                    run({e for e in population if rng.getrandbits(1)}, 'random')
    even = binary_fixture(cube(3), 'pago', set(), rng)
    odd = binary_fixture(cube(3), 'pago', {0}, rng)
    return dict(cases=dict(counts), expanded_WL=wl_countermodel(even, odd))


def suite_two(rng, quick):
    path3 = graph_from_edges(3, [(0, 1), (1, 2)])
    graph_list = [('K2xK3', cartesian([clique(2), clique(3)]), [2, 3])]
    if not quick:
        graph_list += [('H(2,3)', cartesian([clique(3)] * 2), [3, 3]),
                       ('H(2,4)', cartesian([clique(4)] * 2), [4, 4]),
                       ('H(3,3)', cartesian([clique(3)] * 3), [3, 3, 3]),
                       ('C4xK3', cartesian([cube(2), clique(3)]), [2, 2, 3]),
                       ('K3xP3', cartesian([clique(3), path3]), [3, 3])]
    report = {}
    for name, base, sizes in graph_list:
        results = []
        for twists in (set(), {rng.randrange(len(base))}):
            data = decode_binary(binary_fixture(base, 'pago', twists, rng), 'pago')
            geom = coordinates(data.base, feder(data.base))
            check(sorted(geom[0]) == sizes, 'Feder factor sizes')
            result = rectangle_solve(data, geom)
            check(result == len(twists), name)
            results.append(result)
        report[name] = dict(charges=results, prime_orders=sizes)
    chord = cube(3)
    link(chord, 0, 7)
    for twisted in (False, True):
        data = decode_binary(binary_fixture(chord, 'half', {(0, 7)} if twisted else set(), rng), 'half')
        u, v = [j for j, ns in enumerate(data.base) if len(ns) == 4]
        core = graph_from_edges(8, set(edges(data.base)) - {pair(u, v)})
        geom = coordinates(core, feder(core))
        check(geom[0] == (2, 2, 2) and rectangle_solve(data, geom) == twisted,
              'extra edge lost from parity')
    report['H3+chord'] = dict(charges=[0, 1], twist_on_chord=True)
    for m in ((3,) if quick else (2, 3, 4, 5, 6)):
        base = folded(m)
        if m == 2:
            for g in (set(), {(0, 1)}):
                check(binary_cube(binary_fixture(base, 'half', g, rng), 'half') == len(g), 'FQ2')
            report['FQ2'] = dict(charges=[0, 1], simple_base='K2')
            continue
        for twists in (set(), {rng.choice(edges(base))}):
            data = decode_binary(binary_fixture(base, 'half', twists, rng), 'half')
            charts = 0
            for geom in folded_coordinates(data.base):
                check(rectangle_solve(data, geom) == len(twists), 'folded cube parity')
                charts += 1
        report['FQ%d' % m] = dict(charges=[0, 1], charts_per_instance=charts)
    return report


def suite_three(rng, quick):
    cases = [(1, 3), (2, 4), (3, 3)] if quick else (
        [(1, 5), (2, 4)] + [(3, q) for q in (2, 3, 4, 5, 8)] + [(4, 4)])
    report = {}
    for n, q in cases:
        base = cube(n)
        es = edges(base)
        answers = []
        for residue in range(q):
            g = {e: rng.randrange(q) for e in es}
            g[es[0]] = (g[es[0]] + residue - sum(g.values())) % q
            ans = cyclic_solve(cyclic_fixture(base, q, g, rng))
            check(ans == residue, ('cyclic charge', n, q, residue, ans))
            answers.append(ans)
        report['H%d_Z%d' % (n, q)] = answers
    return report


def suite_four(rng, quick):
    report = {}
    for n in ((3,) if quick else (3, 4)):
        for positions in (set(), {0}) if quick else (set(), {0}, {0, 2}):
            raw, colors = ring_fixture(n, positions, rng)
            answer, padded, atoms = padded_check(raw, colors, rng)
            check(answer == len(positions) % 2, 'ring oracle')
        report['G%d' % n] = dict(class_width=n, padded_vertices=padded,
                                  padded_CFI_atoms=atoms, input_atoms=len(raw),
                                  twist_cases=2 if quick else 3)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--quick', action='store_true')
    parser.add_argument('--output', type=Path, default=Path(__file__).with_name('verification.json'))
    parser.add_argument('--seed', type=int, default=20261209)
    args = parser.parse_args()
    start = time.perf_counter()
    result = dict(mode='quick' if args.quick else 'full', seed=args.seed, status='running', suites={})
    suite = None
    try:
        for i, suite in enumerate((suite_one, suite_two, suite_three, suite_four), 1):
            since = time.perf_counter()
            result['suites'][suite.__name__] = dict(
                checks=suite(random.Random(args.seed + i), args.quick),
                seconds=round(time.perf_counter() - since, 4))
        result['status'] = 'passed'
    except Exception as exc:
        result.update(status='failed', failed_suite=suite.__name__, error=repr(exc))
        raise
    finally:
        result['seconds'] = round(time.perf_counter() - start, 4)
        output = json.dumps(result, indent=2, sort_keys=True) + '\n'
        args.output.write_text(output, encoding='utf-8')
        print(output, end='')


if __name__ == '__main__':
    main()
