# Exact Set Cover Benchmark (Python)

`main.py` reads a batch of exact set cover instances (from
`$MAKEFUN_INPUT_DIR/<id>.in`, falling back to `/input`, or stdin locally)
and writes the minimum number of subsets covering each universe, or -1
when impossible, one integer per line.

Method: dominated-set removal, then iterative-deepening branch and bound
on bitmask integers. Each node prunes with a top-k gain bound (which also
gives a minimum-gain filter for sets that can belong to a k-cover), a
packing bound, and parallel bitmask counters of how many filtered sets
cover each element, branching on an element covered by the fewest
filtered sets. Failed uncovered masks are memoised.
