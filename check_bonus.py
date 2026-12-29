"""Exact finite stress checks for the two-type entropy estimates. Python 3.10+."""
from collections import Counter
from itertools import product
from math import comb
import json


def shift(u, i, step):
    return u[:i] + (u[i]+step,) + u[i+1:]


def neighbors(u):
    for i in range(len(u)):
        for step in (-1, 1):
            yield shift(u, i, step)


def edge(u, v):
    return (u, v) if u < v else (v, u)


def switch(d):
    zero = (0,) * (d-1)
    block = set(product(range(4), *([range(-2, 3)]*(d-1))))
    middle = {(1,)+zero, (2,)+zero}
    original = {edge(u, shift(u, 0, 1)) for u in block if u[0] in (0, 2)}
    changed = {edge(u, v) for u in middle for v in neighbors(u) if v not in middle}
    for u in block:
        r = sum(map(abs, u[1:]))
        if u[0] in (0, 3) and r:
            i = next(i for i in range(1,d) if u[i])
            if u[i] in (-2, 1):
                changed.add(edge(u, shift(u,i,1)))
        elif u[0] == 1 and r >= 2:
            changed.add(edge(u, shift(u,0,1)))
    for links, heavy in ((original,set()), (changed,middle)):
        assert all(u in block and v in block for u,v in links)
        assert all(sum(abs(a-b) for a,b in zip(u,v)) == 1 for u,v in links)
        deg = Counter(u for pair in links for u in pair)
        for site in block:
            assert deg[site] == (2*d-1 if site in heavy else 1)
            for v in neighbors(site):
                e = edge(site,v)
                if v not in block:
                    assert e not in links
                if (site in heavy) != (v in heavy):
                    assert e in links
        assert all(edge(a,b) not in links for a in heavy for b in heavy if a != b)
    return dict(d=d, volume=len(block), dimers=len(original), changed_open=len(changed),
                changed_B=len(middle), outer_changes=0)


def closed_box():
    """Two independent counts by A multiplicity, including every boundary label.
    One method tries binary internal edges. The other tries vertex types and
    an independent direction choice at each vertex, matching ternary edge colors.
    For fixed types, each direction set compatible with an exterior half edge has
    multiplicity three. No infinite-volume claim follows from this small check.
    """
    sites = list(product(range(2), repeat=3))
    edges = [(i,j) for i,u in enumerate(sites) for j,v in enumerate(sites)
             if i<j and v in set(neighbors(u))]
    assert len(edges) == 12
    binary = Counter()
    for mask in range(1<<len(edges)):
        deg = Counter(u for e,pair in enumerate(edges) if mask>>e & 1 for u in pair)
        A = {i for i in range(8) if deg[i]<=1}
        if any((i in A)!=(j in A) and not (mask>>e & 1)
               for e,(i,j) in enumerate(edges)):
            continue
        ways = 1
        for i in range(8):
            ways *= comb(3,1-deg[i] if i in A else deg[i]-2)
        binary[len(A)] += ways
    ternary = Counter()
    # Local rows encode the colors at the three inward edges, with the
    # multiplicity of possible colors on the three outer half edges.
    rows = []
    for colors in product("oab",repeat=6):
        if colors.count("o")==1 and colors.count("a")==5:
            rows.append((colors[:3],1))
        if colors.count("o")==5 and colors.count("b")==1:
            rows.append((colors[:3],0))
    local = Counter(rows)
    assert sum(local.values()) == 12
    # The cube graph is bipartite. Assign one side, sum the other independently.
    left = [u for u in sites if sum(u)%2==0]
    right = [u for u in sites if u not in left]
    for chosen in product(local,repeat=4):
        assigned = dict(zip(left,chosen))
        ways = 1
        a = 0
        for row in chosen:
            ways *= local[row]
            a += row[1]
        for v in right:
            tri = tuple(assigned[shift(v,i,1-2*v[i])][0][i] for i in range(3))
            if (tri,1) in local:
                a += 1
                ways *= local[(tri,1)]
            else:
                ways *= local[(tri,0)]
        if ways:
            ternary[a] += ways
    assert ternary == binary and binary[0] == binary[8] > 0
    return dict(binary_internal=2**12, color_half_assignments=len(local)**4,
                by_A=dict(sorted(binary.items())), total=sum(binary.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O. Checks require assertions.")
    print(json.dumps({"switch":[switch(d) for d in range(3,7)],"D_2":closed_box()},
                     indent=2,sort_keys=True))
