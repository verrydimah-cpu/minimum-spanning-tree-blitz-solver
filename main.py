# Minimum Spanning Tree Blitz solver.
#
# Reads one undirected weighted graph from /input/<id>.in (the only file in
# /input) and writes the exact total weight of a minimum spanning tree, or
# -1 when the graph is not connected, to /output/<id>.out.
#
# Method: Kruskal's algorithm, tuned for CPython.
#   * Parsing uses the standard library's C JSON scanner: the input format
#     is fixed (decimal integers separated by one space, LF per line), so
#     turning the separators into commas yields a JSON array of integers
#     that the C scanner parses far faster than split()+int().  A plain
#     split()+int() fallback covers interpreters without the scanner.
#   * Each edge is packed into a single int, (w << 32) | (u << 16) | v
#     (n <= 50000 < 65536), so sorting the edge list is a fast C sort of
#     ints ordered by weight, and the weight is only decoded for edges
#     that actually join the tree.
#   * The union-find scan adapts to the graph's shape: component labels
#     with small-to-large relabelling for dense graphs (most edges join
#     vertices already in one component), plain union-by-size for sparse
#     graphs, and union-by-size with path halving in between.
#   * When every weight is tiny, edges are packed as (w << 17) | index
#     instead: within one weight the indices are already in order, which
#     the sort exploits, and endpoints are read back from the parsed
#     numbers by index.
# All arithmetic is exact Python integer arithmetic, so totals past 2**63
# are written in full.  Loops never join the tree (their ends always share
# a component) and repeated edges are handled naturally by Kruskal.

import gc
import os

gc.disable()

_TABLE = bytes.maketrans(b" \n", b",,")


def _make_scanner():
    """Return the C JSON scanner, or None if it is unavailable."""
    try:
        from _json import make_scanner

        class _Context:
            object_hook = None
            object_pairs_hook = None
            parse_float = float
            parse_int = int
            parse_constant = None
            strict = True
            memo = {}

        scan = make_scanner(_Context())
        if scan("[0]", 0)[0] != [0]:
            return None
        return scan
    except Exception:
        return None


_SCAN = _make_scanner()


def _parse(data):
    if _SCAN is not None:
        # The trailing separator becomes a comma; the appended 0 is one
        # harmless extra number after the last edge.
        return _SCAN("[" + data.translate(_TABLE).decode() + "0]", 0)[0]
    return list(map(int, data.split()))


def _scan_label(edges, n):
    """Kruskal scan with component labels (dense graphs)."""
    comp = list(range(n))
    members = [[i] for i in range(n)]
    total = 0
    taken = 0
    need = n - 1
    for e in edges:
        ru = comp[(e >> 16) & 65535]
        rv = comp[e & 65535]
        if ru != rv:
            if len(members[ru]) < len(members[rv]):
                ru, rv = rv, ru
            for x in members[rv]:
                comp[x] = ru
            members[ru] += members[rv]
            total += e >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _scan_plain(edges, n):
    """Kruskal scan, union by size (sparse graphs)."""
    parent = [-1] * n  # negative at a root: minus the component size
    total = 0
    taken = 0
    need = n - 1
    for e in edges:
        ru = (e >> 16) & 65535
        while parent[ru] >= 0:
            ru = parent[ru]
        rv = e & 65535
        while parent[rv] >= 0:
            rv = parent[rv]
        if ru != rv:
            if parent[ru] > parent[rv]:
                ru, rv = rv, ru
            parent[ru] += parent[rv]
            parent[rv] = ru
            total += e >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _scan_halving(edges, n):
    """Kruskal scan, union by size with path halving."""
    parent = [-1] * n
    total = 0
    taken = 0
    need = n - 1
    for e in edges:
        u = (e >> 16) & 65535
        pu = parent[u]
        if pu < 0:
            ru = u
        else:
            ru = u
            while pu >= 0:
                ppu = parent[pu]
                if ppu < 0:
                    ru = pu
                    break
                parent[ru] = ppu
                ru = ppu
                pu = parent[ru]
        v = e & 65535
        pv = parent[v]
        if pv < 0:
            rv = v
        else:
            rv = v
            while pv >= 0:
                ppv = parent[pv]
                if ppv < 0:
                    rv = pv
                    break
                parent[rv] = ppv
                rv = ppv
                pv = parent[rv]
        if ru != rv:
            if parent[ru] > parent[rv]:
                ru, rv = rv, ru
            parent[ru] += parent[rv]
            parent[rv] = ru
            total += e >> 32
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def _scan_small_weights(edges, nums, n):
    """Kruskal scan for (weight << 17) | index edges; endpoints by index."""
    parent = [-1] * n
    total = 0
    taken = 0
    need = n - 1
    for e in edges:
        i = 2 + 3 * (e & 131071)
        u = nums[i]
        pu = parent[u]
        if pu < 0:
            ru = u
        else:
            ru = u
            while pu >= 0:
                ppu = parent[pu]
                if ppu < 0:
                    ru = pu
                    break
                parent[ru] = ppu
                ru = ppu
                pu = parent[ru]
        v = nums[i + 1]
        pv = parent[v]
        if pv < 0:
            rv = v
        else:
            rv = v
            while pv >= 0:
                ppv = parent[pv]
                if ppv < 0:
                    rv = pv
                    break
                parent[rv] = ppv
                rv = ppv
                pv = parent[rv]
        if ru != rv:
            if parent[ru] > parent[rv]:
                ru, rv = rv, ru
            parent[ru] += parent[rv]
            parent[rv] = ru
            total += e >> 17
            taken += 1
            if taken == need:
                break
    return total if taken == need else -1


def solve(data):
    nums = _parse(data)
    n = nums[0]
    m = nums[1]
    if n == 1:
        return 0
    if m < n - 1:
        return -1
    # Short lines hint at small weights; confirm before taking that path.
    # (Tiny-weight graphs average ~13 bytes per edge; graphs mixing zero
    # and giant weights average far more and skip the check entirely.)
    if len(data) < 15 * m:
        weights = nums[4::3]
        if max(weights) < 1024:
            edges = [(w << 17) | i for i, w in enumerate(weights)]
            edges.sort()
            return _scan_small_weights(edges, nums, n)
        del weights
    it = iter(nums[2:])
    edges = [(w << 32) | (u << 16) | v for u, v, w in zip(it, it, it)]
    del nums
    edges.sort()
    if m > 8 * n:
        return _scan_label(edges, n)
    if m < 2 * n:
        return _scan_plain(edges, n)
    return _scan_halving(edges, n)


def main():
    name = os.listdir("/input")[0]
    with open("/input/" + name, "rb") as f:
        data = f.read()
    answer = solve(data)
    with open("/output/" + name[:-2] + "out", "w") as f:
        f.write(str(answer) + "\n")


if __name__ == "__main__":
    main()
