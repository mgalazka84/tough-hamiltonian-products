"""Reproduce the finite checks. Requires Python 3.10+ and the standard library."""
import argparse
import json
from fractions import Fraction
from itertools import combinations
from pathlib import Path

from products import (bipartite, block_cycle, cartesian, edges, four_blocks,
                      graph, join_copies, join_cycle, leaf_clique_join, obstruction, product_cycle)


def require(condition, label):
    if not condition:
        raise ValueError(f"verification failed: {label}")


def bit_rows(g):
    return [sum(1 << v for v in row) for row in g]


def components(rows, remaining):
    count = 0
    while remaining:
        count += 1
        frontier = remaining & -remaining
        remaining ^= frontier
        while frontier:
            bit = frontier & -frontier
            frontier ^= bit
            new = rows[bit.bit_length() - 1] & remaining
            remaining ^= new
            frontier |= new
    return count


def toughness(g):
    """Minimum cut ratio by full subset enumeration; None means infinity."""
    rows = bit_rows(g)
    n = len(g)
    answer = None
    for keep in range(1, 1 << n):
        count = components(rows, keep)
        if count > 1:
            ratio = Fraction(n - keep.bit_count(), count)
            if answer is None or ratio < answer:
                answer = ratio
    return answer


def one_tough(t):
    return t is None or t >= 1


def path_endpoints(g, start=None):
    """Held-Karp endpoint masks for paths using exactly each vertex subset."""
    n = len(g)
    rows = bit_rows(g)
    ends = [0] * (1 << n)
    for u in range(n):
        if start is None or start == u:
            ends[1 << u] = 1 << u
    for subset in range(1, 1 << n):
        choices = subset
        while choices:
            bit = choices & -choices
            choices ^= bit
            if ends[subset ^ bit] & rows[bit.bit_length() - 1]:
                ends[subset] |= bit
    return ends


def minimum_cover(g):
    ends = path_endpoints(g)
    best = [0] + [len(g) + 1] * (len(ends) - 1)
    for subset in range(1, len(ends)):
        pivot = subset & -subset
        # The part of the partition containing pivot is unique.
        available = subset ^ pivot
        part = available
        while True:
            path = part | pivot
            if ends[path]:
                best[subset] = min(best[subset], 1 + best[subset ^ path])
            if not part:
                break
            part = (part - 1) & available
    return best[-1]


def verify_paths(g, paths, cyclic=False):
    vertices = [u for path in paths for u in path]
    require(sorted(vertices) == list(range(len(g))), "spanning partition")
    for path in paths:
        require(bool(path), "nonempty path")
        for u, v in zip(path, path[1:]):
            require(v in g[u], "path adjacency")
        if cyclic:
            require(len(path) >= 3 and path[0] in g[path[-1]], "closing edge")


def small_products():
    seen = good = bad = boundary = 0
    for h in range(1, 5):
        possible = list(combinations(range(h), 2))
        for mask in range(1 << len(possible)):
            f = graph(h, [e for i, e in enumerate(possible) if mask & (1 << i)])
            if not one_tough(toughness(f)):
                continue
            seen += 1
            for a in range(1, 4):
                for b in range(a, 8):
                    if (a+b)*h > 14:
                        continue
                    actual = toughness(cartesian(bipartite(a, b), f))
                    require(one_tough(actual) == (b <= a*h), "product cut criterion")
                    if b <= a*h:
                        good += 1
                    else:
                        bad += 1
                    if b == a*h and b >= 2:
                        require(actual == 1, "boundary toughness")
                        boundary += 1
    return {"labelled_one_tough_factors": seen, "positive": good,
            "negative": bad, "exact_boundary_cases": boundary, "max_order": 14}


def explicit_obstruction():
    h = obstruction()
    p = minimum_cover(h)
    tau = toughness(h)
    require(p == 2 and tau == 1, "small obstruction invariants")
    verify_paths(h, [[5, 0, 1, 6, 10, 7, 2], [8, 3, 4, 9]])
    x = cartesian(bipartite(2, 12), h)
    observed = (len(x), len(edges(x)))
    cut_size = 2*len(h)
    survivors = ((1 << len(x)) - 1) ^ ((1 << cut_size) - 1)
    count = components(bit_rows(x), survivors)
    require(observed == (154, 614) and count == 12, "154-vertex example")
    return {"factor_order": len(h), "factor_edges": len(edges(h)),
            "factor_toughness_exact": str(tau), "factor_path_number_exact": p,
            "product_order": observed[0], "product_edges": observed[1],
            "cut_size": cut_size, "components_after_cut": count,
            "product_path_number_lower_bound": count*p - cut_size}


def family_factors():
    tested = 0
    for d in range(2, 6):
        for t in range(1, 4):
            h = leaf_clique_join(d, t)
            if len(h) > 12:
                continue
            require(one_tough(toughness(h)), "family factor toughness")
            require(minimum_cover(h) == max(1, (d+1)//2 - t), "family path number")
            rows = bit_rows(h)
            full = (1 << len(h)) - 1
            for cut in combinations(range(len(h)), t):
                remaining = full ^ sum(1 << v for v in cut)
                require(components(rows, remaining) == 1, "family lower connectivity")
            cut = [0, *range(2*d, len(h))]
            require(components(rows, full ^ sum(1 << v for v in cut)) > 1,
                    "family upper connectivity")
            tested += 1
    return tested


def cycle_lifts():
    checked = 0
    for k in range(2, 10):
        for h in range(3, 31):
            # A nontrivial relabelling; no dependence on natural cyclic order.
            cycle = list(range(0, h, 2)) + list(range(1, h, 2))[::-1]
            f = graph(h, zip(cycle, cycle[1:] + cycle[:1]))
            order = product_cycle(k, cycle)
            require(sorted(order) == list(range(k*h*(h+1))), "lift coverage")
            for u, v in zip(order, order[1:] + order[:1]):
                a, i = divmod(u, h)
                b, j = divmod(v, h)
                require((a == b and j in f[i]) or
                        (i == j and (a < k) != (b < k)), "Cartesian adjacency")
            checked += 1
    return checked


def petersen():
    return graph(10, [(i, (i+1) % 5) for i in range(5)] +
                 [(i, 5+i) for i in range(5)] +
                 [(5+i, 5+(i+2) % 5) for i in range(5)])


def positive_chains():
    k4 = graph(4, combinations(range(4), 2))
    prism = cartesian(graph(2, [(0, 1)]), graph(3, combinations(range(3), 2)))
    cube = graph(8, [(u, u ^ (1 << bit)) for u in range(8) for bit in range(3)])
    samples = [(k4, [0, 1, 2, 3]), (prism, [0, 1, 2, 5, 4, 3]),
               (cube, [0, 1, 3, 2, 6, 7, 5, 4])]
    orders = []
    for g, cycle in samples:
        verify_paths(g, [cycle], cyclic=True)
        for v in range(len(g)):
            f, _, _ = four_blocks(g, v)
            cert = block_cycle(g, cycle, v)
            verify_paths(f, [cert], cyclic=True)
        # One full Cartesian construction per source; v is the last tested root.
        h = join_copies(2, f)
        inner = join_cycle(2, cert)
        verify_paths(h, [inner], cyclic=True)
        x = cartesian(bipartite(2, 2*len(h)), h)
        verify_paths(x, [product_cycle(2, inner)], cyclic=True)
        orders.append(len(x))
    # Exercise both joins in the amplified construction on the smallest source.
    f, _, _ = four_blocks(k4)
    path = block_cycle(k4, [0, 1, 2, 3])
    inner = join_copies(3, f)
    h = join_copies(2, inner)
    certificate = product_cycle(2, join_cycle(2, join_cycle(3, path)))
    x = cartesian(bipartite(2, 2*len(h)), h)
    verify_paths(x, [certificate], cyclic=True)
    return {"source_root_pairs": sum(len(g) for g, _ in samples),
            "single_join_product_orders": orders, "double_join_product_order": len(x)}


def negative_chain():
    g = petersen()
    f, local, ports = four_blocks(g)
    block = graph(9, [(local[u], local[v]) for u, v in edges(g) if 0 not in (u, v)])
    feasible = sum(bool(path_endpoints(block, u)[-1] & (1 << v))
                   for u, v in combinations(ports, 2))
    require(feasible == 0, "Petersen port obstruction")
    require(all(len(row) == 3 for row in f), "cubic negative example")
    rows = bit_rows(f)
    full = (1 << len(f)) - 1
    tested = 0
    for size in range(3):
        for cut in combinations(range(len(f)), size):
            mask = sum(1 << v for v in cut)
            require(components(rows, full ^ mask) == 1, "three-connectivity")
            tested += 1
    h = join_copies(2, f)
    order = 2*len(h)*(len(h)+1)
    return {"block_order": len(block), "terminal_pairs_tested": 3,
            "traceable_terminal_pairs": feasible, "four_block_order": len(f),
            "cuts_of_size_at_most_two_checked": tested, "product_order": order,
            "product_path_number_lower_bound": 2*len(h)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export-example", type=Path, metavar="FILE",
                        help="also save the full 154-vertex undirected edge list as JSON")
    args = parser.parse_args()
    report = {"small_cut_tests": small_products(), "example": explicit_obstruction(),
              "family_factors": family_factors(), "lifted_cycles": cycle_lifts(),
              "positive_reduction": positive_chains(),
              "negative_reduction": negative_chain()}
    if args.export_example:
        x = cartesian(bipartite(2, 12), obstruction())
        args.export_example.write_text(json.dumps({"order": len(x), "edges": edges(x)},
                                                  indent=2) + "\n", encoding="utf-8")
    print(json.dumps(report, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
