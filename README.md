# Hamiltonicity and path covers in 1-tough Cartesian products

Python constructors and finite checks for a 154-vertex counterexample and polynomial reductions on Cartesian products. Question 3.1 of [Hrastnik Ladinek et al., *Graphs and Combinatorics* 42 (2026), article 7](https://doi.org/10.1007/s00373-025-03005-5) asks whether 1-toughness implies Hamiltonicity when both factors are 2-connected.

## Reproduce the checks

Python 3.10 or later, standard library only. Run these commands from the repository directory.

```sh
python3 verify.py > reproduced.json
diff -u results.json reproduced.json
python3 verify.py --export-example example154.json
```

The optional export is an undirected edge list for the 154-vertex product. A vertex with first coordinate `i` and second coordinate `j` is numbered `i*h+j`, where `h` is the order of the second factor. Every edge is listed once. For the 11-vertex factor, 0 to 4 are the clique vertices, 5 to 9 are their respective private neighbors before joining, and 10 is universal.

## Construct your own reduction instance

The source is a simple 3-connected cubic graph. A cyclic ordering in the optional `cycle` field supplies a positive certificate. Omit the repeated initial vertex. For example, save this as `k4.json`.

```json
{"order":4,"edges":[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],"cycle":[0,1,2,3]}
```

```sh
python3 reduce.py k4.json --k 2 > factors.json
python3 reduce.py k4.json --k 2 --amplify 3 --full-edges > amplified.json
```

The output gives the two part sizes of the complete bipartite first factor, the full second factor, the product order, and a conditional lower bound for non-Hamiltonian sources. A supplied cycle adds a spanning cycle of the product. With `--full-edges` the output also contains the Cartesian edge list. For the two commands above the product orders are 1,404 and 12,960. Explicit output and large amplification parameters can require substantial memory.

## What the checks establish

- `products.py` constructs the graphs and positive cycle witnesses. `reduce.py` checks the source degree and connectivity and builds the factors. The parameter `k` is the vertex connectivity of **each factor**.
- `verify.py` enumerates vertex subsets to compute toughness exactly on small inputs. It checks all labelled 1-tough factors of order at most four, with `1 <= a <= 3`, `a <= b <= 7`, and product order at most 14. There are 54 eligible products, of which 5 lie on the nontrivial equality boundary.
- On the 11-vertex factor a subset dynamic program computes the minimum number of vertex-disjoint ordinary paths, allowing singleton paths. The value is 2. An explicit two-path cover is also checked. The product edge count and the components left by the 22-vertex cut are computed directly. The resulting product lower bound is obtained by the path-deletion inequality.
- The constructor `products.leaf_clique_join(d, t)` gives the second factor with a clique of d parents, d private leaves, and t universal vertices. The tests compute its path number and 1-toughness and verify its connectivity (t+1) for all 11 parameter pairs with 2 <= d <= 5, 1 <= t <= 3, and 2d+t <= 12. For fixed k >= 2, the products with t = k-1 and first factor K(k,k(2d+t)) give the sequence with a linear lower bound on the number of paths.
- The verifier checks 224 lifted cycles by independently testing the Cartesian adjacency rule. End-to-end positive witnesses use the tetrahedron, triangular prism, and cube, with an additional test for a twice-joined input.
- For a negative test, the program deletes a vertex of the Petersen graph and checks all three pairs of remaining attachment vertices by subset dynamic programming. None admits a spanning path between the pair. Four copies give a cubic graph of order 36 whose connectivity is checked after all 667 deletions of at most two vertices. A spanning path would have to traverse some endpoint-free copy through two attachment vertices. The conditional lower bound on the resulting 11,100-vertex product is 148. Planarity is used only in the NP-hardness source theorem; this finite negative test uses the Petersen graph.
- Finite enumeration and explicit witnesses verify the listed instances. Toughness of the larger products and the general complexity and approximation bounds follow from the mathematical arguments.

The source of NP-hardness is the Hamiltonian **cycle** theorem for planar cubic 3-connected graphs of [Garey, Johnson and Tarjan (1976)](https://doi.org/10.1137/0205049).
