"""Railway from population alone: a bridge-free peak core, then spurs that serve dense cells.

Reads  {"people": [[x, y, n], ...], "peaks": [[x, y], ...]}
Writes {"nodes": [[x, y], ...], "links": [[a, b], ...], "peaks": [node of peak 0, ...]}

Method
1. Core: minimum spanning tree over the peaks (they all have to be joined anyway), then the
   cheapest edge that removes each bridge, cheapest bridge first, so no single break can
   strand a peak with almost no extra track.
2. Detour: add the peak-to-peak edge that cuts graph distance most per km, until the budget
   is spent or nothing is left that saves more than half its own length.
3. Population: greedy spurs, best people-gained-per-km first, each attached to the nearest
   point of the existing track, so cells chain off earlier spurs instead of all reaching back
   to the core. Coverage is measured the way the scorer measures it: everyone within 1 km of
   a straight piece of track.
4. Deterministic: no random numbers, no clock, no files. Same city, same answer.
"""
import json, sys, math, itertools
import numpy as np
from scipy.spatial import cKDTree
import networkx as nx

COVER = 0.75      # stop adding spurs at this share of everyone living within 1 km of track
BUDGET = 1200.0   # km of spur track allowed at most
SHARE = 0.05     # bridge km allowed as a share of our own track
AUG = 200.0       # km allowed for pushing the bridge share down to SHARE
DMAX = 60.0       # km allowed for cutting the detour between peaks
DGAIN = 0.5       # only add a detour edge if it saves more than half its own length


def dist(P):
    return np.sqrt(((P[:, None, :] - P[None, :, :]) ** 2).sum(-1))


def mst_edges(D):
    n = len(D)
    inm = np.zeros(n, bool)
    inm[0] = True
    out = []
    while not inm.all():
        C = np.where(inm[:, None] & ~inm[None, :], D, np.inf)
        i, j = np.unravel_index(np.argmin(C), C.shape)
        inm[j] = True
        out.append((int(i), int(j)))
    return out


def bridge_free(n, edges, D, share_target, budget):
    """Make the core nearly bridge-free — not perfectly. A few bridges are fine and cheap:
    the real railway itself has 3-13% of its track as a single break, so beating that is
    enough, and every bridge we leave alone is track we do not have to pay for."""
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for a, b in edges:
        G.add_edge(a, b, km=float(D[a, b]))
    have = {tuple(sorted(e)) for e in edges}
    spent = 0.0

    def bridge_km():
        return sum(G[u][v]["km"] for u, v in nx.bridges(G))

    while spent < budget:
        brs = list(nx.bridges(G))
        total = sum(d["km"] for *_, d in G.edges(data=True))
        if not brs or bridge_km() <= share_target * total:
            return G
        brs.sort(key=lambda e: G[e[0]][e[1]]["km"], reverse=True)
        a, b = brs[0]
        G.remove_edge(a, b)
        comp = nx.node_connected_component(G, a)
        G.add_edge(a, b, km=float(D[a, b]))
        best = None
        rest = np.setdiff1d(np.arange(n), np.fromiter(comp, int, len(comp)))
        if not len(rest):
            return G
        for u in comp:
            d = D[u, rest]
            for k in np.argsort(d, kind="stable"):
                v = int(rest[k])
                key = (min(u, v), max(u, v))
                if key in have:
                    continue
                if best is None or d[k] < best[0]:
                    best = (float(d[k]), u, v, key)
                break
        if best is None:
            return G
        d, u, v, key = best
        G.add_edge(u, v, km=d)
        have.add(key)
        spent += d


def cut_detour(G, D, n, budget, target=1.42):
    spent = 0.0
    while spent < budget:
        Gn = G.subgraph(nx.node_connected_component(G, 0))
        core = [i for i in range(n) if i in Gn]
        sp = dict(nx.all_pairs_dijkstra_path_length(Gn, weight="km"))
        best = None
        for a, b in itertools.combinations(core, 2):
            if G.has_edge(a, b):
                continue
            g = sp[a].get(b)
            e = float(D[a, b])
            if g is None or e < 1e-6 or g <= e * 1.02:
                continue
            gain = (g - e) / e
            if best is None or gain > best[0]:
                best = (gain, a, b, e)
        if best is None or best[0] < DGAIN:
            break
        _, a, b, e = best
        G.add_edge(a, b, km=e)
        spent += e
    return G


def spurs(G, X, cover_want, budget):
    """Attach uncovered cells to the nearest point of the track (a node or a segment)."""
    segs = [[u, v, float(d["km"])] for u, v, d in G.edges(data=True)]
    nodes = {}
    for k in G.nodes:
        xy = G.nodes[k].get("xy")
        nodes[int(k)] = (float(xy[0]), float(xy[1]))
    cell, wts = X[:, :2], X[:, 2]
    total = float(wts.sum())
    ctree = cKDTree(cell)
    covered = np.zeros(len(X), bool)
    mass = 0.0

    def mark(a, b):
        nonlocal mass
        A, B = np.array(a, float), np.array(b, float)
        c = (A + B) / 2
        cand = ctree.query_ball_point(c, float(np.hypot(*(B - A)) / 2) + 1.02)
        if not cand:
            return
        idx = np.array(sorted(cand))
        AB = B - A
        L2 = float((AB ** 2).sum()) or 1e-9
        t = np.clip(((cell[idx] - A) @ AB) / L2, 0, 1)
        d = np.sqrt(((cell[idx] - (A + t[:, None] * AB)) ** 2).sum(1))
        hit = idx[d <= 1.0]
        new = hit[~covered[hit]]
        if len(new):
            covered[new] = True
            mass += float(wts[new].sum())

    for u, v, _ in segs:
        mark(nodes[u], nodes[v])

    nxt = max(nodes) + 1
    spent = 0.0
    while mass / total < cover_want and spent < budget and nxt < 59000:
        unc = np.where(~covered)[0]
        if not len(unc):
            break
        take = unc[np.argsort(-wts[unc], kind="stable")[:300]]
        P = cell[take]
        A = np.array([nodes[s[0]] for s in segs])
        B = np.array([nodes[s[1]] for s in segs])
        AB = B - A
        L2 = np.maximum((AB ** 2).sum(1), 1e-9)
        AP = P[:, None, :] - A[None]
        t = np.clip((AP * AB[None]).sum(2) / L2[None], 0, 1)
        proj = A[None] + t[:, :, None] * AB[None]
        d = np.maximum(np.sqrt(((P[:, None, :] - proj) ** 2).sum(2)), 1e-3)
        # gain: everyone within 1 km of the spur itself, not only of the cell it was aimed at.
        # A long spur runs through dense strips and serves them on the way; scoring just the
        # tip would put the track where the people are not.
        j = np.argmin(d, axis=1)          # nearest piece of track for each candidate cell
        gain = np.zeros(len(take))
        for k in range(len(take)):
            a = proj[k, j[k]]
            Lk = float(d[k, j[k]])
            stop = max(Lk - 0.95, 0.0)
            tip = a + (P[k] - a) * (stop / Lk if Lk > 1e-6 else 0.0)
            AB = tip - a
            if float((AB ** 2).sum()) < 1e-12:
                gain[k] = 0.0
                continue
            cand = ctree.query_ball_point((a + tip) / 2, float(np.hypot(*AB) / 2) + 1.02)
            if not cand:
                continue
            idx = np.array(sorted(cand))
            L2 = float((AB ** 2).sum())
            tt = np.clip(((cell[idx] - a) @ AB) / L2, 0, 1)
            dd = np.sqrt(((cell[idx] - (a + tt[:, None] * AB)) ** 2).sum(1))
            hit = idx[dd <= 1.0]
            gain[k] = float(wts[hit[~covered[hit]]].sum())
        # a spur that stops 1 km short still serves the cell, so the effective cost is d - 0.95
        cost = np.maximum(d - 0.95, 0.08)
        val = gain[:, None] / cost
        k, s = np.unravel_index(np.argmax(val), val.shape)
        ci = int(take[k])
        u, v, _ = segs[s]
        pt = (float(proj[k, s][0]), float(proj[k, s][1]))
        L = float(d[k, s])
        # split the segment at the projection (no length added) ...
        G.remove_edge(u, v)
        G.add_node(nxt, xy=pt)
        G.add_edge(u, nxt, km=float(math.dist(nodes[u], pt)))
        G.add_edge(nxt, v, km=float(math.dist(nodes[v], pt)))
        nodes[nxt] = pt
        segs[s] = [u, nxt, 0.0]
        segs.append([nxt, v, 0.0])
        mark(nodes[u], pt)
        mark(pt, nodes[v])
        # ... then a spur towards the cell. It only has to come within 1 km of it, so it can
        # stop short: reaching the cell itself would be track nobody needs.
        cellpt = np.array([cell[ci][0], cell[ci][1]], float)
        tip = np.array(pt, float) + (cellpt - np.array(pt, float)) * ((L - 0.95) / L if L > 1.0 else 0.0)
        tippt = (float(tip[0]), float(tip[1]))
        m = nxt + 1
        G.add_node(m, xy=tippt)
        G.add_edge(nxt, m, km=float(math.dist(pt, tippt)))
        nodes[m] = tippt
        segs.append([nxt, m, 0.0])
        mark(pt, tippt)
        spent += float(math.dist(pt, tippt))
        nxt = m + 1
    return G, nodes


def main(city_path, out_path):
    city = json.load(open(city_path))
    P = np.array(city["peaks"], float)
    n = len(P)
    D = dist(P)
    G = bridge_free(n, mst_edges(D), D, share_target=SHARE, budget=AUG)
    G = cut_detour(G, D, n, budget=DMAX)
    for i in range(n):
        G.nodes[i]["xy"] = (float(P[i][0]), float(P[i][1]))
    G, nodes = spurs(G, np.array(city["people"], float), COVER, BUDGET)
    keys = sorted(nodes)
    ids = {k: i for i, k in enumerate(keys)}
    out = {"nodes": [[float(nodes[k][0]), float(nodes[k][1])] for k in keys],
           "links": [[ids[u], ids[v]] for u, v in G.edges()],
           "peaks": [ids[i] for i in range(n)]}
    for i in range(n):                     # a peak node must sit exactly on its peak
        out["nodes"][ids[i]] = [float(P[i][0]), float(P[i][1])]
    json.dump(out, open(out_path, "w"))
    return out


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
