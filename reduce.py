"""Build the two explicit factors of a gap-reduction instance from a cubic graph."""
import argparse
import json
import sys
from itertools import combinations
from pathlib import Path

from products import (bipartite, block_cycle, cartesian, edges, four_blocks,
                      graph, join_copies, join_cycle, product_cycle)


def connected_after(g, cut):
    remaining = set(range(len(g))).difference(cut)
    start = remaining.pop()
    stack = [start]
    while stack:
        u = stack.pop()
        new = remaining.intersection(g[u])
        remaining.difference_update(new)
        stack.extend(new)
    return not remaining


def read_source(data):
    n = data["order"]
    if not isinstance(n, int) or n < 4:
        raise ValueError("the source needs an integer order of at least four")
    g = graph(n, data["edges"])
    if any(len(row) != 3 for row in g):
        raise ValueError("the source must be cubic")
    if any(not connected_after(g, cut) for cut in combinations(range(n), 2)):
        raise ValueError("the source must be 3-connected")
    cycle = data.get("cycle")
    if cycle is not None:
        if sorted(cycle) != list(range(n)) or any(
                y not in g[x] for x, y in zip(cycle, cycle[1:] + cycle[:1])):
            raise ValueError("invalid input Hamilton cycle")
    return g, cycle


def reduce_instance(data, k, amplify=None, full_edges=False):
    if k < 2 or (amplify is not None and amplify < 2):
        raise ValueError("k and the optional amplification parameter must be at least two")
    g, cycle = read_source(data)
    f, _, _ = four_blocks(g)
    cert = None if cycle is None else block_cycle(g, cycle)
    negative_bound = 2
    if amplify is not None:
        f = join_copies(amplify, f)
        negative_bound = amplify * (negative_bound - 1)
        if cert is not None:
            cert = join_cycle(amplify, cert)
    h = join_copies(k, f)
    n = len(h)
    negative_bound = k * (negative_bound - 1)
    output = {"K_parts": [k, k*n], "H": {"order": n, "edges": edges(h)},
              "product_order": k*n*(n+1), "product_toughness": 1,
              "path_number_lower_bound_if_source_nonhamiltonian": k*n*(negative_bound-1)}
    if full_edges:
        output["product_edges"] = edges(cartesian(bipartite(k, k*n), h))
    if cert is not None:
        output["product_cycle"] = product_cycle(k, join_cycle(k, cert))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="JSON with order, edges and optional cycle")
    parser.add_argument("--k", type=int, default=2, help="exact connectivity of both factors")
    parser.add_argument("--amplify", type=int, metavar="S", help="insert an additional J_S join")
    parser.add_argument("--full-edges", action="store_true", help="include all Cartesian edges")
    args = parser.parse_args()
    try:
        data = json.loads(args.source.read_text(encoding="utf-8"))
        result = reduce_instance(data, args.k, args.amplify, args.full_edges)
    except (OSError, KeyError, TypeError, ValueError) as error:
        parser.error(str(error))
    json.dump(result, sys.stdout, separators=(",", ":"))
    print()


if __name__ == "__main__":
    main()
