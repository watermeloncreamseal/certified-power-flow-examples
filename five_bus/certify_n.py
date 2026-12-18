#!/usr/bin/env python3
"""Rigorous certification of real power-flow solutions for a lossless 4-bus PV network.

Model (unit voltage magnitudes, bus 1 = slack with theta_1 = 0):

    P_i = sum_{j != i} b_ij sin(theta_i - theta_j),   i = 2, 3, 4

Method: Krawczyk interval-Newton test at 50 significant digits (mpmath interval
arithmetic). For each approximate solution m we build a box X = m +/- r and
evaluate

    K(X) = m - Y f(m) + (I - Y J(X)) (X - m),   Y ~ J(m)^{-1}.

If K(X) lies strictly inside X, then X contains exactly one zero of f.
The parameters are read as exact decimals and enclosed in intervals, so the
result holds for those exact decimal values. Distinctness: the boxes are
pairwise disjoint on the torus. We check that the minimum torus distance between
box centres is more than twice the largest box radius.

Usage:
    python3 certify.py CERT_DIR

CERT_DIR must contain:
    params.txt            one line: b12 b13 b14 b23 b24 b34 P2 P3 P4  (exact decimals)
    approx_solutions.txt  one approximate solution per line: theta_2 theta_3 theta_4

Exit code 0 if every listed solution is certified and the boxes are disjoint.
"""
import os
import sys

from mpmath import mp, iv, mpf, matrix

mp.dps = 50
iv.dps = 50

NB = 4
EDGES = []
def set_n(n):
    global NB, EDGES
    NB = n
    EDGES[:] = [(i, j) for i in range(n) for j in range(i + 1, n)]
set_n(4)


def bmat(vals, ctx):
    b = [[ctx.mpf(0)] * NB for _ in range(NB)]
    for (i, j), s in zip(EDGES, vals):
        b[i][j] = b[j][i] = ctx.mpf(s)
    return b


def F(th, b, P, ctx):
    t = [ctx.mpf(0)] + list(th)
    return [sum(b[i][j] * ctx.sin(t[i] - t[j]) for j in range(NB) if j != i) - P[i - 1]
            for i in range(1, NB)]


def Jac(th, b, ctx):
    t = [ctx.mpf(0)] + list(th)
    m = NB - 1
    J = [[ctx.mpf(0)] * m for _ in range(m)]
    for i in range(1, NB):
        for j in range(NB):
            if j == i:
                continue
            c = b[i][j] * ctx.cos(t[i] - t[j])
            J[i - 1][i - 1] += c
            if j >= 1:
                J[i - 1][j - 1] -= c
    return J


def krawczyk(m, bm, Pm, bi, Pi):
    Y = mp.inverse(matrix(Jac(m, bm, mp)))
    for r in [mpf('1e-30'), mpf('1e-20'), mpf('1e-12'), mpf('1e-8')]:
        X = [iv.mpf([mk - r, mk + r]) for mk in m]
        mi = [iv.mpf(mk) for mk in m]
        fm = F(mi, bi, Pi, iv)
        JX = Jac(X, bi, iv)
        K = []
        for i in range(NB - 1):
            s = iv.mpf(m[i]) - sum(iv.mpf(Y[i, k]) * fm[k] for k in range(NB - 1))
            for j in range(NB - 1):
                cij = (iv.mpf(1) if i == j else iv.mpf(0)) - sum(iv.mpf(Y[i, k]) * JX[k][j] for k in range(NB - 1))
                s += cij * (X[j] - mi[j])
            K.append(s)
        if all(K[i].a > X[i].a and K[i].b < X[i].b for i in range(NB - 1)):
            return True, r
    return False, None


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    d = sys.argv[1]
    params = open(os.path.join(d, 'params.txt')).read().split()
    n = next((k for k in range(3, 12) if k * (k - 1) // 2 + k - 1 == len(params)), None)
    assert n, "params.txt must hold n(n-1)/2 edge weights then n-1 injections"
    set_n(n)
    ne = n * (n - 1) // 2
    bs, Ps = params[:ne], params[ne:]
    bm, Pm = bmat(bs, mp), [mpf(p) for p in Ps]
    bi, Pi = bmat(bs, iv), [iv.mpf(p) for p in Ps]

    approx = []
    for line in open(os.path.join(d, 'approx_solutions.txt')):
        parts = line.split()
        if len(parts) == NB - 1:
            approx.append([mpf(x) for x in parts])

    twopi = 2 * mp.pi
    results = []
    for x0 in approx:
        x = matrix(x0)
        for _ in range(40):  # high-precision Newton refinement (n-dim)
            fx = matrix(F(list(x), bm, Pm, mp))
            Jx = matrix(Jac(list(x), bm, mp))
            dx = mp.lu_solve(Jx, fx)
            x = x - dx
            if mp.norm(dx) < mpf(10) ** -45:
                break
        m = [x[k] for k in range(NB - 1)]
        ok, r = krawczyk(m, bm, Pm, bi, Pi)
        results.append((ok, m, r, mp.det(matrix(Jac(m, bm, mp)))))

    def tdist(u, v):
        return max(min((ui - vi) % twopi, twopi - (ui - vi) % twopi) for ui, vi in zip(u, v))

    n = len(results)
    minsep = min(tdist(results[i][1], results[j][1]) for i in range(n) for j in range(i + 1, n))
    maxr = max((c[2] for c in results if c[2] is not None), default=mpf(1))

    print(f"{NB} buses; edge weights (b12 b13 ... in lexicographic order) | injections: {' '.join(bs)} | {' '.join(Ps)}")
    for ok, m, r, dj in results:
        th = ', '.join(mp.nstr(mi % twopi, 12) for mi in m)
        print(f"{'CERTIFIED' if ok else 'FAILED   '}  theta = ({th})  "
              f"box radius {mp.nstr(r, 2) if r else '-'}  det J = {mp.nstr(dj, 4)}")
    ncert = sum(c[0] for c in results)
    disjoint = minsep > 2 * maxr
    print(f"\n{ncert}/{n} boxes certified; min pairwise torus separation {mp.nstr(minsep, 4)} "
          f"vs max box radius {mp.nstr(maxr, 2)} -> boxes {'disjoint' if disjoint else 'NOT disjoint'}")
    if ncert == n and disjoint:
        print(f"RESULT: at least {n} distinct real solutions (rigorous)")
        sys.exit(0)
    print("RESULT: certification incomplete")
    sys.exit(1)


if __name__ == '__main__':
    main()
