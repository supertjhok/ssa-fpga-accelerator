"""Recover the waveforms drawn as vector graphics in S. S. Woo's thesis (MIT, 2016), Figs. 2-16(b) and 4-7.

usage: python extract_fig47.py THESIS.pdf OUT_DIR
The thesis is not distributed here.  Only summary statistics are kept in results/; the
waveforms go to OUT_DIR, which should be outside the repository.
Needs PyMuPDF.
"""
import sys
import fitz
import numpy as np

GREY = (0.15, 0.15, 0.15)


def polylines(page):
    res, cur = [], None
    for g in page.get_drawings():
        col = tuple(round(c, 2) for c in (g["color"] or ()))
        if col == GREY:
            continue
        for it in g["items"]:
            if it[0] != "l":
                continue
            a, b = it[1], it[2]
            if cur and cur[0] == col and abs(cur[1][-1][0] - a.x) < 1e-3 and abs(cur[1][-1][1] - a.y) < 1e-3:
                cur[1].append((b.x, b.y))
            else:
                cur = (col, [(a.x, a.y), (b.x, b.y)])
                res.append(cur)
    return [np.array(v) for _, v in res if len(v) > 1000]


def regular(v, x0, width, span, y0, height, top, n):
    """Page coordinates to a series on the original sample grid (n samples over span seconds)."""
    t, y = (v[:, 0] - x0) / width * span, (y0 - v[:, 1]) / height * top
    i = np.round(t / span * n).astype(int)
    return np.interp(np.arange(i.max() + 1), i, y)


if __name__ == "__main__":
    doc, out = fitz.open(sys.argv[1]), sys.argv[2]
    P = polylines(doc[140])
    left, right, W, H = 121.084, 333.684, 164.778, 173.194
    data = {}
    for key, idx, x0, y0, n in (("a_copasi", (0, 1), left, 295.553, 2700), ("a_chip", (2, 3), right, 295.553, 4500),
                                ("b_copasi", (4, 5, 6), left, 536.054, 2700), ("b_chip", (7, 8, 9), right, 536.054, 4500)):
        X = [regular(P[i], x0, W, 9.0, y0, H, 400.0, n) for i in idx]
        m = min(map(len, X))
        data[key] = np.array([x[:m] for x in X])
        print(key, data[key].shape, data[key][:, n // 90:].mean(1).round(1))
    np.savez(out + "/fig47.npz", **data)
    G = polylines(doc[76])
    np.savez(out + "/fig216.npz", **{f"t{i}": regular(v, 201.2, 219.7, 20.0, 553.6, 170.6, 1600.0, 10000) for i, v in enumerate(G)})
    print("gene chip traces:", len(G))
