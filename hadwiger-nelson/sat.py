"""k-colourability of a unit-distance graph as SAT.

Encoding (as in Heule and Przybocki):
  x[v,c] for each vertex v and colour c
  at least one colour per vertex, no edge monochromatic,
  plus clique hints: a triangle uses at least one colour out of any k-2
  (for k = 4: at least one of any two colours).
Symmetry breaking: the three vertices of a triangle with largest total degree
get colours 1, 2, 3.

Usage: python3 sat.py data/P_17.json [k]
"""

import json
import subprocess
import sys
import tempfile
import time
from itertools import combinations


def var(v, c, k):
    return v * k + c + 1


def triangles(n, edges):
    nbr = [set() for _ in range(n)]
    for u, v in edges:
        nbr[u].add(v)
        nbr[v].add(u)
    out = []
    for u, v in edges:
        a, b = min(u, v), max(u, v)
        for w in nbr[a] & nbr[b]:
            if w > b:
                out.append((a, b, w))
    return out, nbr


def encode(n, edges, k=4, fix_triangle=True):
    tris, nbr = triangles(n, edges)
    cls = []
    for v in range(n):
        cls.append([var(v, c, k) for c in range(k)])
    for u, v in edges:
        for c in range(k):
            cls.append([-var(u, c, k), -var(v, c, k)])
    # A triangle misses exactly k-3 colours, so any k-2 colours include one it uses.
    for t in tris:
        for cs in combinations(range(k), k - 2):
            cls.append([var(x, c, k) for x in t for c in cs])
    if fix_triangle and tris:
        best = max(tris, key=lambda t: sum(len(nbr[x]) for x in t))
        for c, x in enumerate(best):
            cls.append([var(x, c, k)])
    return cls, n * k


def write_dimacs(path, cls, nvars):
    with open(path, "w") as f:
        f.write(f"p cnf {nvars} {len(cls)}\n")
        for c in cls:
            f.write(" ".join(map(str, c)) + " 0\n")


def solve_cadical(cls, nvars, extra=()):
    """Run the CaDiCaL binary. Returns (is_sat, model or None, seconds)."""
    with tempfile.NamedTemporaryFile("w", suffix=".cnf", delete=False) as f:
        path = f.name
    write_dimacs(path, cls, nvars)
    t0 = time.time()
    r = subprocess.run(["cadical", "-q", *extra, path], capture_output=True, text=True)
    dt = time.time() - t0
    if r.returncode == 20:
        return False, None, dt
    if r.returncode == 10:
        model = set()
        for line in r.stdout.splitlines():
            if line.startswith("v "):
                model.update(int(x) for x in line[2:].split() if int(x) > 0)
        return True, model, dt
    raise RuntimeError(f"cadical exit {r.returncode}: {r.stderr[:500]}")


def colouring_from_model(model, n, k):
    col = []
    for v in range(n):
        col.append(next(c for c in range(k) if var(v, c, k) in model))
    return col


def main():
    path = sys.argv[1]
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    g = json.load(open(path))
    n, edges = len(g["points"]), [tuple(e) for e in g["edges"]]
    cls, nv = encode(n, edges, k)
    sat, model, dt = solve_cadical(cls, nv)
    if sat:
        col = colouring_from_model(model, n, k)
        bad = [e for e in edges if col[e[0]] == col[e[1]]]
        assert not bad, "solver returned an improper colouring"
        print(f"{path}: {k}-colourable (checked), {dt:.1f}s")
    else:
        print(f"{path}: NOT {k}-colourable, {dt:.1f}s")


if __name__ == "__main__":
    main()
