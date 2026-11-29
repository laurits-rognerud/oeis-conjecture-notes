"""Check the row-sum bound; optional argument: local OEIS b402613.txt."""
import sys
from collections import Counter

# Literal replay compares all prior outputs directly with the queried column.
small = 100
history = []
rows = []
for n in range(small+1):
    row = []
    for k in range(n+1):
        v = history.count(k)
        row.append(v)
        history.append(v)
    rows.append(row)

# Independently verify disjoint witness counts and within-row contributions.
for n,row in enumerate(rows):
    early = 0
    for r in range(n):
        bad = sum(v>n for v in rows[r])
        assert (n+1)*bad <= (r+1)*(r+2)//2
        early += bad
    assert 6*early <= n*(n+2)
    intra = sum(i<v<=n for i,v in enumerate(row))
    assert sum(row) == n*(n+1)//2-early+intra
    assert intra <= n
print("Every intermediate count, all r<n<=100: passed.")

reference = {}
if len(sys.argv)>1:
    with open(sys.argv[1]) as stream:
        reference = dict(tuple(map(int,line.split())) for line in stream if line.strip() and not line.lstrip().startswith("#"))
    assert set(reference) == set(range(10001))

# A sparse counter is faster than literal history scans for the large range.
counts = Counter()
for n in range(10001):
    total = 0
    for k in range(n+1):
        v = counts[k]
        counts[v] += 1
        total += v
    if n<=small:
        assert total == sum(rows[n])
    assert n*(2*n+1) <= 6*total <= 3*n*(n+3)
    if reference:
        assert total == reference[n]
assert total == 46134545
print("Every row 0..10000: two-sided inequality passed; final sum",total)
if reference:
    print("All 10,001 published b-file values matched.")
