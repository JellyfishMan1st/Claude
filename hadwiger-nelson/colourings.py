"""Find display colourings: a 4-colouring of P_16, and a 4-colouring of P_27
with the centre point removed (the paper reports this exists)."""
import json, sys, time
import sat

g = json.load(open("data/P_27.json"))
pts, added = g["points"], g["added_at"]
E = [tuple(e) for e in g["edges"]]
origin = next(i for i, p in enumerate(pts) if not any(p))

def colour(vertices, k=4):
    idx = {v: i for i, v in enumerate(vertices)}
    sub = [(idx[a], idx[b]) for a, b in E if a in idx and b in idx]
    cls, nv = sat.encode(len(vertices), sub, k)
    ok, model, dt = sat.solve_cadical(cls, nv)
    assert ok, "unexpectedly not colourable"
    col = sat.colouring_from_model(model, len(vertices), k)
    assert all(col[a] != col[b] for a, b in sub)
    return {v: col[idx[v]] for v in vertices}, dt

which = sys.argv[1]
if which == "16":
    vs = [i for i in range(len(pts)) if added[i] <= 16]
else:
    vs = [i for i in range(len(pts)) if i != origin]
c, dt = colour(vs)
print(which, len(vs), f"{dt:.0f}s")
json.dump({str(k): v for k, v in c.items()}, open(f"data/colour_{which}.json", "w"))
