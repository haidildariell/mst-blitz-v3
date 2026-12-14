"""Minimum spanning tree total weight, exact integer arithmetic.

Reads the single graph file in /input and writes the answer to the
matching file in /output.  Evolution of the v2 adaptive Kruskal,
attacking the two dominant costs, parsing and sorting:

- The header alone settles trivial cases (one vertex, or too few
  edges to connect the graph) without tokenising the whole file.
- The body is parsed in one C-level pass: separators become commas
  and the standard library JSON scanner (the same C scanner the
  json module uses, imported directly to skip that package's import
  cost) returns every integer at once.  A length check guards the
  result, with a plain split-and-map fallback.
- Dense graphs run Kruskal on only the lightest slice of edges,
  then contract the resulting components and keep just the lightest
  edge between each pair of components, so a vertex whose edges are
  all heavy no longer forces a full sort plus a rescan.
- Small-integer weights (a sampled maximum, then verified) are
  bucketed by weight instead of sorted.
- Otherwise Kruskal scans edge indices sorted by weight, with a
  same-parent quick reject before any find walk.

Weights are Python integers throughout, so totals past 2**63 stay
exact.
"""

import heapq
import os

try:
    from _json import make_scanner

    class _ScanContext:
        object_hook = None
        object_pairs_hook = None
        parse_float = float
        parse_int = int
        parse_constant = float
        strict = True

        def __init__(self):
            self.memo = {}

    _scan = make_scanner(_ScanContext())
except Exception:  # pragma: no cover - scanner is stdlib on CPython
    _scan = None

_SEPARATORS = bytes.maketrans(b" \n", b",,")


def _kruskal(order, us, vs, ws, parent, size, need, total=0, got=0):
    """Scan edges in the given order, unioning into parent/size."""
    for i in order:
        u = us[i]
        v = vs[i]
        ru = parent[u]
        rv = parent[v]
        if ru == rv:
            continue
        if ru != u:
            while parent[ru] != ru:
                parent[ru] = parent[parent[ru]]
                ru = parent[ru]
            parent[u] = ru
        if rv != v:
            while parent[rv] != rv:
                parent[rv] = parent[parent[rv]]
                rv = parent[rv]
            parent[v] = rv
        if ru != rv:
            if size[ru] < size[rv]:
                ru, rv = rv, ru
            parent[rv] = ru
            size[ru] += size[rv]
            total += ws[i]
            got += 1
            if got == need:
                break
    return total, got


def _parse(data, m):
    """Return the three flat columns (us, vs, ws)."""
    if _scan is not None:
        try:
            ints = _scan(
                (b"[" + data.translate(_SEPARATORS)[:-1] + b"]").decode(), 0
            )[0]
        except Exception:
            ints = None
        if ints is not None and len(ints) == 3 * m + 2:
            return ints[2::3], ints[3::3], ints[4::3]
    toks = data.split()
    us = list(map(int, toks[2::3]))
    vs = list(map(int, toks[3::3]))
    ws = list(map(int, toks[4::3]))
    return us, vs, ws


def _dense(us, vs, ws, n, m, parent, size, need):
    """Lightest-slice Kruskal, then contract and finish exactly."""
    k = 4 * n
    if k < 1024:
        k = 1024
    if k > m:
        k = m
    lightest = heapq.nsmallest(k, range(m), key=ws.__getitem__)
    lightest.sort(key=ws.__getitem__)
    total, got = _kruskal(lightest, us, vs, ws, parent, size, need)
    if got == need:
        return total
    # Component id per vertex after the slice forest.
    comp = [0] * n
    ids = {}
    for x in range(n):
        r = x
        while parent[r] != r:
            parent[r] = parent[parent[r]]
            r = parent[r]
        cid = ids.get(r)
        if cid is None:
            cid = len(ids)
            ids[r] = cid
        comp[x] = cid
    c = len(ids)
    # Only the lightest edge between each pair of components can
    # belong to the contracted minimum spanning tree.
    best = {}
    get = best.get
    for u, v, w in zip(us, vs, ws):
        cu = comp[u]
        cv = comp[v]
        if cu != cv:
            if cu > cv:
                cu, cv = cv, cu
            key = cu * c + cv
            cur = get(key)
            if cur is None or w < cur:
                best[key] = w
    if len(best) < c - 1:
        return -1
    parent2 = list(range(c))
    size2 = [1] * c
    got2 = 0
    for w, key in sorted((w, key) for key, w in best.items()):
        cu, cv = divmod(key, c)
        ru = parent2[cu]
        rv = parent2[cv]
        if ru == rv:
            continue
        while parent2[ru] != ru:
            parent2[ru] = parent2[parent2[ru]]
            ru = parent2[ru]
        while parent2[rv] != rv:
            parent2[rv] = parent2[parent2[rv]]
            rv = parent2[rv]
        if ru != rv:
            if size2[ru] < size2[rv]:
                ru, rv = rv, ru
            parent2[rv] = ru
            size2[ru] += size2[rv]
            total += w
            got2 += 1
            if got2 == c - 1:
                return total
    return -1


def solve(data):
    nl = data.find(b"\n")
    head = data[:nl].split()
    n = int(head[0])
    m = int(head[1])
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    us, vs, ws = _parse(data, m)
    parent = list(range(n))
    size = [1] * n
    need = n - 1
    if m == need:
        total, got = _kruskal(range(m), us, vs, ws, parent, size, need)
        return total if got == need else -1
    if m > 6 * n:
        return _dense(us, vs, ws, n, m, parent, size, need)
    if max(ws[::613]) <= 64:
        mx = max(ws)
        if mx <= 64:
            buckets = [[] for _ in range(mx + 1)]
            for i, w in enumerate(ws):
                buckets[w].append(i)
            total = 0
            got = 0
            for bucket in buckets:
                total, got = _kruskal(
                    bucket, us, vs, ws, parent, size, need, total, got
                )
                if got == need:
                    return total
            return -1
    order = sorted(range(m), key=ws.__getitem__)
    total, got = _kruskal(order, us, vs, ws, parent, size, need)
    return total if got == need else -1


def main(input_dir="/input", output_dir="/output"):
    name = os.listdir(input_dir)[0]
    with open(os.path.join(input_dir, name), "rb") as f:
        data = f.read()
    answer = solve(data)
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    out_path = os.path.join(output_dir, out_name)
    try:
        with open(out_path, "w") as f:
            f.write(str(answer) + "\n")
    except FileNotFoundError:
        os.makedirs(output_dir, exist_ok=True)
        with open(out_path, "w") as f:
            f.write(str(answer) + "\n")


if __name__ == "__main__":
    main()
