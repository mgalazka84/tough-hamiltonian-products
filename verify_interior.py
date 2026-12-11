"""Finite checks for the strict toughness case. Run with Python 3.10+."""
import json
from fractions import Fraction
from itertools import combinations

from products import (bipartite, block_cycle, cartesian, four_blocks, graph,
                      join_copies, join_cycle, obstruction, product_cycle)
from verify import bit_rows, components, one_tough, require, toughness, verify_paths


def is_bipartite(g):
    colors = {}
    for start in range(len(g)):
        if start in colors:
            continue
        colors[start] = 0
        stack = [start]
        while stack:
            vertex = stack.pop()
            for neighbor in g[vertex]:
                if neighbor not in colors:
                    colors[neighbor] = 1 - colors[vertex]
                    stack.append(neighbor)
                elif colors[neighbor] == colors[vertex]:
                    return False
    return True


def all_small_cuts():
    checked = 0
    for h in range(1, 5):
        pairs = list(combinations(range(h), 2))
        for mask in range(1 << len(pairs)):
            factor = graph(h, [edge for i, edge in enumerate(pairs) if mask & (1 << i)])
            if not one_tough(toughness(factor)):
                continue
            for a in range(1, 5):
                for b in range(a, 9):
                    order = (a + b) * h
                    if order > 16:
                        continue
                    actual = toughness(cartesian(bipartite(a, b), factor))
                    if b >= a*h and b >= 2:
                        require(actual == Fraction(a*h, b), "exact cut ratio")
                    elif b < a*h:
                        require(actual is not None and actual >= 1, "interior toughness")
                        require((actual == 1) == is_bipartite(factor), "interior equality criterion")
                        if actual > 1:
                            lower = 1 + Fraction(1, (order - 1) // 2)
                            require(actual >= lower, "strict lower bound")
                    else:
                        require(actual is None, "two-vertex complete graph")
                    checked += 1
    return checked


def strict_cycle(k, cycle):
    """Delete the optional large-part fiber at index zero and relabel later fibers."""
    h = len(cycle)
    start, stop = k*h, (k + 1)*h
    order = product_cycle(k, cycle)
    return [v if v < start else v-h for v in order if not start <= v < stop]


def check_cycles():
    checked = 0
    for k in range(2, 10):
        for h in range(3, 31):
            cycle = list(range(0, h, 2)) + list(range(1, h, 2))[::-1]
            factor = graph(h, zip(cycle, cycle[1:] + cycle[:1]))
            lifted = strict_cycle(k, cycle)
            order = (k + k*h - 1)*h
            require(sorted(lifted) == list(range(order)), "strict lift coverage")
            for u, v in zip(lifted, lifted[1:] + lifted[:1]):
                x, i = divmod(u, h)
                y, j = divmod(v, h)
                adjacent = (x == y and j in factor[i]) or (i == j and (x < k) != (y < k))
                require(adjacent, "strict lift edge")
            checked += 1
    return checked


def example_cut():
    factor = obstruction()
    product = cartesian(bipartite(2, 12), factor)
    chosen = {10, 0, 1, 2, 3}  # Universal vertex and the first four parents.
    kept = sum(1 << (11*x + j) for x in range(14) for j in range(11)
               if (j in chosen) == (x < 2))
    removed = len(product) - kept.bit_count()
    count = components(bit_rows(product), kept)
    require((removed, count) == (72, 62), "explicit toughness upper bound")
    return {"deleted": removed, "components": count, "ratio": str(Fraction(removed, count))}


def double_join_order():
    graph_k4 = graph(4, combinations(range(4), 2))
    blocks, _, _ = four_blocks(graph_k4)
    path = block_cycle(graph_k4, [0, 1, 2, 3])
    factor = join_copies(2, join_copies(3, blocks))
    product = cartesian(bipartite(2, 2*len(factor)-1), factor)
    cycle = strict_cycle(2, join_cycle(2, join_cycle(3, path)))
    verify_paths(product, [cycle], cyclic=True)
    return len(product)


if __name__ == "__main__":
    results = {
        "small_product_triples": all_small_cuts(),
        "strict_cycle_lifts": check_cycles(),
        "explicit_cut": example_cut(),
        "strict_double_join_order": double_join_order(),
    }
    print(json.dumps(results, indent=2, sort_keys=True))
