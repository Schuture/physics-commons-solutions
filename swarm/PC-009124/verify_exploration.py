#!/usr/bin/env python3
"""Small exact tests of the graph identities used for radial percolation.

Python 3. No external libraries. Every configuration has integer weight one.
These examples are finite diagnostics and do not test any scaling estimate.
"""

from collections import Counter, defaultdict, deque
from functools import lru_cache
from math import atan2

# Coordinates are scaled by fixed positive factors on the x and y axes.
# The even pairs are lattice vertices. Midpoints have a separate tag.
CORNERS = ((2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1))
NEIGHBORS = ((3, 1), (0, 2), (-3, 1), (-3, -1), (0, -2), (3, -1))
SOURCE = ("leaf",)


def face(center):
    x, y = center
    vertices = [(2*(x+i), 2*(y+j)) for i, j in CORNERS]
    edges = set()
    for p, q in zip(vertices, vertices[1:]+vertices[:1]):
        mid = ((p[0]+q[0])//2, (p[1]+q[1])//2, "mid")
        edges.add((p, mid))
        edges.add((q, mid))
    return frozenset(edges)


def graph(edges):
    adj = defaultdict(set)
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    return adj


def route(adj, u, v, forbidden=frozenset()):
    """One path by breadth-first search, avoiding specified vertices."""
    queue = deque([u])
    prev = {u: None}
    while queue:
        a = queue.popleft()
        if a == v:
            path = [v]
            while prev[path[-1]] is not None:
                path.append(prev[path[-1]])
            return tuple(reversed(path))
        for b in adj[a]:
            if b not in prev and b not in forbidden:
                prev[b] = a
                queue.append(b)
    return ()


def edge_set(path):
    return {(u, v) if len(u) == 2 else (v, u)
            for u, v in zip(path, path[1:])}


def trace(edges, source=SOURCE):
    """Component from the source in an odd-terminal edge subset."""
    adj = graph(edges)
    path = [source]
    while True:
        cand = adj[path[-1]] - set(path[-2:-1])
        if not cand:
            return tuple(path)
        assert len(cand) == 1
        path.append(next(iter(cand)))


def cycle_sums(faces):
    """Boundaries mod two of every subset of faces, ordered by bit mask."""
    sums = [set()]
    for f in faces:
        sums.extend([a ^ f for a in sums])
    return sums


def pair_counts(faces, entrance, marks):
    """The four-terminal law in the intact block, with a new entrance leaf."""
    adj = graph(set().union(*faces))
    base = {(entrance, SOURCE)} ^ edge_set(route(adj, entrance, marks[0]))
    base ^= edge_set(route(adj, *marks[1:]))
    return Counter(trace(base ^ c)[-1] for c in cycle_sums(faces))


def run(centers):
    faces = tuple(map(face, centers))
    incidence = defaultdict(set)
    for i, f in enumerate(faces):
        for e in f:
            incidence[e].add(i)
    boundary = {e for e, ix in incidence.items() if len(ix) == 1}
    perimeter = graph(boundary)
    a = min(v for v in perimeter if len(v) == 2)
    stub = {(a, SOURCE)}
    g = graph(set(incidence) | stub)
    assert len(g[a]) == 3
    target = (0, 2, "mid")
    assert target in g and target not in perimeter
    # With no blue faces (mask zero), the first turn is to the right.
    # Toggling the first face then makes the first turn to the left.
    wall = [a, min(perimeter[a], key=lambda v: v[1])]
    while wall[-1] != a:
        e, = perimeter[wall[-1]]-{wall[-2]}
        wall.append(e)
    wall_dest = {u: stub | edge_set(wall[:j+1]) for j, u in enumerate(wall)
                 if len(u) == 3}
    dest = tuple(wall_dest)
    triples = [tuple(dest[(len(dest)*j)//4] for j in (1, 2, 3)),
               tuple(dest[len(dest)//2-1:len(dest)//2+2])]
    radial_ref = edge_set(route(g, SOURCE, target))
    sums = cycle_sums(faces)
    total = 1 << len(faces)
    assert len(sums) == total
    # Compare the full distribution, obtaining each path by two methods.
    loop_law = Counter(trace(radial_ref ^ c) for c in sums)
    assert set(p[-1] for p in loop_law) == {target}

    # Discrete contour identity. Use one cyclic triple, encode the
    # partner by an exponent of omega, and add integer coefficients of
    # 1, omega, omega^2. Their weighted sum vanishes iff all three agree.
    marks = triples[0]
    @lru_cache(None)
    def partners(mid):
        base = edge_set(route(g, mid, marks[0])) ^ edge_set(route(g, *marks[1:]))
        return Counter(marks.index(trace(base ^ c, mid)[-1]) for c in sums)

    stars = 0
    for vertex in g:
        if len(vertex) != 2 or vertex in perimeter:
            continue
        x, y = vertex
        around = sorted(g[vertex], key=lambda z: atan2(z[1]-y, z[0]-x))
        assert len(around) == 3
        residual = [0, 0, 0]
        for j, mid in enumerate(around):
            for partner, count in partners(mid).items():
                residual[(j+partner) % 3] += count
        assert residual == [total]*3
        stars += 1

    @lru_cache(None)
    def choices(prefix):
        v = prefix[-1]
        assert len(v) == 2
        unused = g[v]-set(prefix)
        possible = [w for w in unused if route(g, w, target, set(prefix))]
        assert len(possible) in (1, 2)
        # A fresh face meets the current vertex and none of the deleted ones.
        intact = {i for i, f in enumerate(faces)
                  if not any(x in prefix[:-1] or y in prefix[:-1] for x, y in f)}
        fresh = [i for i in intact if any(x == v for x, _ in faces[i])]
        assert len(fresh) == len(possible)-1
        if not fresh:
            return None, possible
        # Positive cross product means a left turn. At the leftmost vertex
        # the incoming segment points to the right.
        w = prefix[-2]
        dx, dy = (1, 0) if w == SOURCE else (v[0]-w[0], v[1]-w[1])
        possible.sort(key=lambda z: dx*(z[1]-v[1])-dy*(z[0]-v[0]))
        return fresh[0], possible  # 0 right, 1 left

    def explore(mask):
        path = [SOURCE, a]
        seen = set()
        while True:
            i, opt = choices(tuple(path))
            if i is None:
                step = opt[0]
            else:
                assert i not in seen
                seen.add(i)
                step = opt[(mask >> i) & 1]
            path.append(step)
            if step == target:
                return tuple(path)
            v, = g[step]-{path[-2]}
            assert v not in path
            path.append(v)

    walks = [explore(mask) for mask in range(total)]
    assert Counter(walks) == loop_law

    @lru_cache(None)
    def active(prefix):
        """Return target block, last entrance and surviving old midpoints."""
        earlier = set(prefix[:-1])
        intact = {i for i, f in enumerate(faces)
                  if all(x not in earlier and y not in earlier for x, y in f)}
        block = {i for i in intact if any(y == target for x, y in faces[i])}
        if not block:
            return (), None, frozenset()
        todo = list(block)
        while todo:
            i = todo.pop()
            add = {j for j in intact-block if faces[j] & faces[i]}
            todo.extend(add)
            block.update(add)
        bgraph = graph(set().union(*(faces[i] for i in block)))
        enter = next(v for v in route(g, prefix[-1], target, earlier) if v in bgraph)
        assert len(enter) == 2
        return tuple(sorted(block)), enter, frozenset(bgraph.keys() & wall_dest.keys())

    prefixes = Counter()
    for path, count in loop_law.items():
        for k in range(2, len(path), 2):
            prefixes[path[:k]] += count
    approach = sum(active(p)[1] is not None and active(p)[1] != p[-1]
                   for p in prefixes)
    forced = sum(choices(p)[0] is None for p in prefixes)
    conditional, interior = 0, 0
    for marks in triples:
        four_ref = edge_set(route(g, SOURCE, marks[0])) ^ edge_set(route(g, *marks[1:]))
        four_law = Counter(trace(four_ref ^ c) for c in sums)
        assert set(p[-1] for p in four_law) <= set(marks)
        four_count = defaultdict(Counter)
        for path, count in four_law.items():
            for k in range(2, len(path), 2):
                four_count[path[:k]][path[-1]] += count
        restricted = {}
        for pref, count in prefixes.items():
            block, enter, surviving = active(pref)
            if set(marks) <= surviving:
                # Each prefix has the same mass while the three marks survive.
                assert sum(four_count[pref].values()) == count
                if (block, enter) not in restricted:
                    restricted[block, enter] = pair_counts([faces[i] for i in block],
                                                           enter, marks)
                small = restricted[block, enter]
                assert all(four_count[pref][m]*(1 << len(block)) == count*small[m]
                           for m in marks)
                conditional += 1
                interior += int(enter != pref[-1])

    # Loss of the initial list while the target still lies in an intact
    # block. Check the chosen restart side, then the law after the shortcut.
    resets = delayed = 0
    for pref, count in prefixes.items():
        block, enter, surviving = active(pref)
        if len(pref) <= 2 or not block or surviving:
            continue
        old, start, prior = active(pref[:-2])
        if not prior:
            continue
        f, _ = choices(pref[:-2])
        assert f in old and f not in block and start == pref[-3]
        F = graph(faces[f])
        if target in F:
            continue  # terminal neighborhood, outside the scope of the test
        cells = [faces[i] for i in block]
        G = graph(set().union(*cells))
        prev, v = pref[-2:]
        while v not in G:
            nxt, = F[v]-{prev}
            prev, v = v, nxt
            assert v != start
        assert enter == v
        resets += 1
        delayed += int(enter != pref[-1])
        observed = Counter()
        for path, weight in loop_law.items():
            if path[:len(pref)] == pref:
                observed[path[path.index(enter):]] += weight
        base = {(enter, SOURCE)} ^ edge_set(route(G, enter, target))
        fresh = Counter(trace(base ^ a)[1:] for a in cycle_sums(cells))
        assert observed.keys() == fresh.keys()
        assert all(observed[p]*(1 << len(block)) == count*fresh[p] for p in fresh)

    # For every coloring and destination, test the common prefix with the
    # chordal interface using the same face bits and a boundary reference arc.
    comparisons = nontrivial = 0
    for path, c in zip(walks, sums):
        last = {}
        for k in range(2, len(path), 2):
            for w in active(path[:k])[2]:
                last[w] = k
        for w, k in last.items():
            chord = trace(wall_dest[w] ^ c)
            assert chord[-1] == w
            assert path[:k] == chord[:k], (w, path[:k], chord[:k])
            comparisons += 1
            nontrivial += int(k > 2)
    print(f"{len(centers)} cells, {total} colorings, {len(loop_law)} radial paths")
    print(f"  {len(prefixes)} vertex prefixes ({forced} forced, {approach} outside target block)")
    print(f"  {conditional} four-terminal prefix laws ({interior} with delayed entrance)")
    print(f"  {stars} elementary contour identities")
    print(f"  {resets} first-reset laws ({delayed} with a connector)")
    print(f"  {comparisons} chordal comparisons ({nontrivial} beyond initial vertex)")


if __name__ == "__main__":
    flower = ((0, 0),) + NEIGHBORS
    run(flower)
    run(flower + ((6, 0), (6, 2), (3, 3)))
