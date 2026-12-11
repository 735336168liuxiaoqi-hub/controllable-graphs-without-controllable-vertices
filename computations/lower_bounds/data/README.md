# Graph catalogue provenance

The order-eight and order-nine catalogues originate in Brendan D. McKay's **Combinatorial Data: Graphs**:
https://users.cecs.anu.edu.au/~bdm/data/graphs.html (accessed 2026-09-15).
McKay's collection releases its data, unless otherwise stated, under
Creative Commons Attribution 4.0; see https://users.cecs.anu.edu.au/~bdm/data/.

The original host was readable through web retrieval, but direct downloads
failed with TLS/HTTP errors. The files were therefore obtained from the
public mirror at https://github.com/jsasplun/neighborhood_prime_labeling,
whose README explicitly attributes them to McKay's collection.
Only graph data were downloaded; no code from that repository was executed.

`mckay_graphs_manifest.json` records the mirror URLs and raw-file hashes
for all graphs of orders eight and nine. The raw counts are 12,346 and
274,668, matching the original catalogue. NetworkX decoding and a connectivity
test produce `graph8c.g6` and `graph9c.g6`, with respectively 11,117 and
261,080 entries, also matching the original catalogue's connected counts.
Their hashes appear in the accompanying screen results and are checked
by the screening program. The connected files are locally filtered from
the all-graph mirror files, not downloaded directly from the original host.

These count and hash checks ensure reproducibility and file identity.
Completeness up to isomorphism relies on the cited catalogue; it is not
independently proved by matching counts or hashes.

## Connected atlas graphs through order 7

`atlas/order1.g6` through `atlas/order7.g6` contain the connected nonempty
entries of the graph atlas of R. C. Read and R. J. Wilson, *An Atlas of
Graphs* (Oxford University Press, 1998), obtained via NetworkX 3.5
`graph_atlas_g()` and `is_connected` and exported with `to_graph6_bytes`
without headers. Counts by order are 1, 1, 2, 6, 21, 112 and 853. These
exports are included for the standard-library Section 5.1 audit. The
modular verifier constructs the same small catalogues using NetworkX.
