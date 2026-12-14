"""Rebuild the Heule-Przybocki growth sequence P_0, P_1, ..., P_T.

Seed: two regular heptagrams (14 points). Directions D: the unit edges of
Haugland's H21 (heptagon + two heptagrams) plus their mirror images.
Each step adds every candidate p + d that is at unit distance (along D) from
the largest number of existing points.

Usage: python3 grow.py [T]   (default 27). Writes data/P_t.json files.
"""

import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

import field as F

OUT = Path(__file__).parent / "data"


def seed_and_directions():
    # Heptagram {7/2}, radius 1/(2 sin(2pi/7)), angles pi/6 + 2pi k/7
    # Heptagram {7/3}, radius 1/(2 sin(3pi/7)), angles 5pi/6 + 2pi k/7
    seed = [F.unit_ratio(14 + 6 * k, 6) for k in range(7)]
    seed += [F.unit_ratio(28 + 6 * k, 9) for k in range(7)]

    # Regular heptagon of side 1 (radius 1/(2 sin(pi/7))). Try every rotation
    # that keeps it in the field and keep the one that braces the heptagrams
    # with 14 extra unit edges, giving Haugland's 42-edge H21.
    seed_c = F.to_complex(F.to_int(seed, F.common_den(seed)), F.common_den(seed))
    best = []
    for m in range(F.N):
        hep = [F.unit_ratio(m + 6 * k, 3) for k in range(7)]
        hc = F.to_complex(F.to_int(hep, F.common_den(hep)), F.common_den(hep))
        links = np.sum(np.abs(np.abs(hc[:, None] - seed_c[None, :]) - 1) < 1e-9)
        if links == 14:
            best.append((m, hep))
    if not best:
        raise RuntimeError("no bracing heptagon found")

    dirs = []
    for m, hep in best:
        h21 = seed + hep
        den = F.common_den(h21)
        iv = F.to_int(h21, den)
        pairs = list(combinations(range(21), 2))
        diffs = np.array([iv[b] - iv[a] for a, b in pairs])
        ok = F.is_unit(diffs, den)
        n_edges = int(ok.sum())
        print(f"heptagon rotation m={m}: H21 has {n_edges} unit edges")
        if n_edges == 42:
            for (a, b), good in zip(pairs, ok):
                if good:
                    d = [h21[b][j] - h21[a][j] for j in range(F.DEG)]
                    dirs.append(d)
                    dirs.append([-x for x in d])
            break
    if len(dirs) != 84:
        raise RuntimeError(f"expected 84 directions, got {len(dirs)}")
    return seed, dirs


def triangles(n, edges):
    nbr = [set() for _ in range(n)]
    for u, v in edges:
        nbr[u].add(v)
        nbr[v].add(u)
    return sum(len(nbr[u] & nbr[v]) for u, v in edges) // 3


def unit_edges(P, den):
    """All pairs at exact unit distance (float prefilter, exact confirm)."""
    c = F.to_complex(P, den)
    dist = np.abs(c[:, None] - c[None, :])
    iu, ju = np.where(np.triu(np.abs(dist - 1) < 1e-7, 1))
    ok = F.is_unit(P[ju] - P[iu], den)
    return [(int(a), int(b)) for a, b, g in zip(iu, ju, ok) if g]


def main(T=27):
    seed, U = seed_and_directions()
    Ubar_int = None
    # Mirror images: complex conjugates.
    den = F.common_den(seed + U)
    Uint = F.to_int(U, den)
    D = np.unique(np.vstack([Uint, F.conj(Uint)]), axis=0)
    P = F.to_int(seed, den)
    print(f"denominator {den}, |D| = {len(D)}")
    OUT.mkdir(exist_ok=True)
    np.save(OUT / "directions.npy", D)

    added_at = [0] * len(P)
    for t in range(T + 1):
        if t > 0:
            cand = (P[:, None, :] + D[None, :, :]).reshape(-1, F.DEG)
            uniq, counts = np.unique(cand, axis=0, return_counts=True)
            have = {tuple(r) for r in P}
            fresh = np.array([tuple(r) not in have for r in uniq])
            uniq, counts = uniq[fresh], counts[fresh]
            best = counts.max()
            new = uniq[counts == best]
            P = np.vstack([P, new])
            added_at += [t] * len(new)
        E = unit_edges(P, den)
        tri = triangles(len(P), E)
        print(f"t={t:2d}  |P|={len(P):5d}  |E|={len(E):5d}  triangles={tri:5d}", flush=True)
        with open(OUT / f"P_{t}.json", "w") as f:
            json.dump(
                {
                    "t": t,
                    "den": int(den),
                    "basis": "z = exp(i*pi/21); point = (1/den) * sum_j c[j] z^j",
                    "points": P.tolist(),
                    "added_at": added_at,
                    "edges": E,
                },
                f,
            )


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 27)
