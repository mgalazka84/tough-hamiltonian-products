"""Finite simple graphs and spanning-cycle certificates for Cartesian products.

Vertices are consecutive integers. Graphs are tuples of immutable neighbor sets.
All constructors produce ordinary, undirected graphs.
"""
from itertools import chain, combinations


def graph(order, edges):
    neighbors = [set() for _ in range(order)]
    for u, v in edges:
        if not (0 <= u < order and 0 <= v < order) or u == v:
            raise ValueError(f"invalid edge {u}, {v} for order {order}")
        neighbors[u].add(v)
        neighbors[v].add(u)
    return tuple(map(frozenset, neighbors))


def edges(g):
    return [(u, v) for u, row in enumerate(g) for v in sorted(row) if u < v]


def bipartite(a, b):
    return graph(a + b, ((i, j) for i in range(a) for j in range(a, a + b)))


def cartesian(g, h):
    n = len(h)
    first = ((u*n + t, v*n + t) for u, v in edges(g) for t in range(n))
    second = ((u*n + t, u*n + w) for t, w in edges(h) for u in range(len(g)))
    return graph(len(g) * n, chain(first, second))


def leaf_clique_join(d, t):
    """H_{d,t}: parents 0..d-1, their private leaves, then t universal vertices."""
    if d < 2 or t < 1:
        raise ValueError("the family requires d >= 2 and t >= 1")
    order = 2*d + t
    links = list(combinations(range(d), 2))
    links.extend((i, d+i) for i in range(d))
    links.extend((u, v) for u in range(2*d, order) for v in range(u))
    return graph(order, links)


def obstruction():
    """The 11-vertex factor H_{5,1} in the 154-vertex example."""
    return leaf_clique_join(5, 1)


def join_copies(s, f):
    """J_s(F): universal vertices 0..s-1, then s successive copies of F."""
    if s < 2 or not f:
        raise ValueError("the construction requires s >= 2 and a nonempty graph")
    n = len(f)
    order = s * (n + 1)
    links = list(combinations(range(s), 2))
    links.extend((u, v) for u in range(s) for v in range(s, order))
    internal = edges(f)
    for i in range(s):
        offset = s + i*n
        links.extend((offset + u, offset + v) for u, v in internal)
    return graph(order, links)


def join_cycle(s, spanning_path):
    """Return a cyclic vertex order in J_s(F) from a spanning path in F."""
    n = len(spanning_path)
    order = []
    for i in range(s):
        order.append(i)
        order.extend(s + i*n + v for v in spanning_path)
    return order


def product_cycle(k, cycle):
    """Lift a cyclic order in H to a cycle in K_{k,kh} square H."""
    h = len(cycle)
    if k < 2 or h < 3 or set(cycle) != set(range(h)):
        raise ValueError("expected k >= 2 and a cyclic ordering of 0..h-1")
    order = []
    for i in range(k*h):
        j = i % h
        order.append((i // h)*h + cycle[j])
        offset = (k + i)*h
        order.extend(offset + cycle[(j - step) % h] for step in range(h))
    return order


# A proper three-edge-coloring of K4. Each color is a perfect matching.
MATCHINGS = (((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2)))


def four_blocks(g, v=0):
    """Replace each K4 vertex by G-v; return graph and maps to block labels."""
    if len(g[v]) != 3:
        raise ValueError("the removed vertex must have three neighbors")
    vertices = [u for u in range(len(g)) if u != v]
    local = {u: i for i, u in enumerate(vertices)}
    ports = [local[u] for u in sorted(g[v])]
    size = len(vertices)
    internal = [(local[x], local[y]) for x, y in edges(g) if v not in (x, y)]
    links = [(b*size + x, b*size + y) for b in range(4) for x, y in internal]
    for color, matching in enumerate(MATCHINGS):
        port = ports[color]
        links.extend((a*size + port, b*size + port) for a, b in matching)
    return graph(4*size, links), local, ports


def block_cycle(g, cycle, v=0):
    """Lift a Hamilton cycle of G through the four-block construction."""
    _, local, ports = four_blocks(g, v)
    position = cycle.index(v)
    path = [local[u] for u in cycle[position + 1:] + cycle[:position]]
    enter, leave = ports.index(path[0]), ports.index(path[-1])
    block, order = 0, []
    for step in range(4):
        forward = step % 2 == 0
        order.extend(block*len(path) + u for u in (path if forward else reversed(path)))
        color = leave if forward else enter
        block = next(b if a == block else a for a, b in MATCHINGS[color]
                     if block in (a, b))
    return order
