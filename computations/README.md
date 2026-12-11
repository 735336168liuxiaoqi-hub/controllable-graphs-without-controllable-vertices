# Minimum orders of connected controllable graphs without controllable vertices

This is the computational supplement to Section 5 of the paper by Xiaoqi Liu and Haiying Shan. After extracting the ZIP, open a terminal in the `computations` directory that contains this README.

The two programs below were tested with Python 3.13.9. Use the default interpreter settings so that assertions are enabled. The graph catalogues are included in this supplement or supplied with NetworkX. After installing the dependencies for the second check, both checks run offline.

## 1. Verify the examples of orders 10, 20 and 36

```sh
python verify_examples.py
```

This program uses the Python standard library. It reconstructs the three graphs in increasing order, checks them against [the graph6 records](examples/witnesses.g6), and verifies their characteristic factors, global controllability and lack of a controllable vertex. It checks the vertex-deleted characteristic polynomials at all 66 vertices.

The final line on success is `PASS: all three graph6 records and witnesses of orders 10, 20, 36.`

| Section | Example | Input |
|---|---|---|
| 5.1 | The 10-vertex graph | [Edge list and certificate](examples/order10_graph.json) |
| 5.2 | A 20-vertex graph with three irreducible factors and a quartic Perron factor | [The two induced subgraphs, attachment sets and certificate](examples/quartic20_certificate.json) |
| 5.3 | A 36-vertex bipartite graph satisfying the same factor conditions | [The two binary matrices and certificate](examples/quartic36_certificate.json) |

For the 20-vertex graph, the certificate and the graph6 record list the vertices in different orders. The permutation is odd, so the walk determinant changes sign. Its residue modulo 1,000,003 is 15,629 in certificate order and 984,374 in graph6 order.

## 2. Exclude smaller orders

Install the [dependencies](requirements.txt) once, then run the lower-bound check.

```sh
python -m pip install -r requirements.txt
python verify_lower_bounds.py
```

This program repeats the enumerations and compares their results with the supplied records. The final line on success is `PASS: verified the lower bounds 10, 20 and 36.`

| Minimum order | What the program checks | Expected result |
|---|---|---|
| 10 | Global and vertex walk matrices for connected graphs of orders 1–9, using modular and fraction-free integer elimination | Among 273,193 graphs, all 85,403 globally controllable graphs have a controllable vertex. [Per-order counts](lower_bounds/minimum10_census.jsonl) |
| 20 | Candidate attachments on fewer than ten vertices, using the necessary conditions in Section 5.2 | For graph orders 3–7, 8 and 9, respectively 225, 248 and 634 marked subsets reach the irreducibility test. All are excluded. [Atlas results](lower_bounds/verification/atlas.log) · [Order 8](lower_bounds/nonbipartite8_results.json) · [Order 9](lower_bounds/nonbipartite9_results.json) |
| 36 | The binary matrices describing a single side of a bipartite graph in Section 5.3 | Matrix orders 5–7 give no candidate. The unique candidate at order 8 has a reducible residual polynomial, so both sides have at least 18 vertices. [Enumeration](lower_bounds/binary_minimum_certificate.json) · [Order-8 candidate](lower_bounds/binary_order8_certificate.json) |

The [catalogue notes](lower_bounds/data/README.md) give the sources of the input graphs. The [checksum manifest](SHA256SUMS.json) lists the files in this supplement.
