"""Explicit local models and real-critical-point counting.

For crossing k, M_k(x,y) = -1/2 x^2 y^2 + a x^2 + bxy + c y^2 - l1 x - l2 y   (unscaled: beta -> b - 1, q -> P).
Coefficients (from derive.py), with d_ij = b_ij - 1 and P = (P1, P2, P3) at buses 1..3 (bus 0 slack):
"""
import numpy as np

def coeffs(d, P):
    d01, d02, d03, d12, d13, d23 = d
    P1, P2, P3 = P
    A = dict(a=(d02-d03-d12+d13)/2, b=d02-d13, c=(-d01+d02+d13-d23)/2, l1=P2+P3, l2=P1+P2)
    B = dict(a=(-d02+d03+d12-d13)/2, b=d03-d12, c=(-d01+d03+d12-d23)/2, l1=P2+P3, l2=P1+P3)
    C = dict(a=(d01-d03-d12+d23)/2, b=d01-d23, c=(d01-d02-d13+d23)/2, l1=P1+P3, l2=P1+P2)
    return {'A': A, 'B': B, 'C': C}

# crossing location and line directions (x along first line, y along second)
GEOM = {'A': ((np.pi, 0, np.pi), (0, 1, 1), (1, 1, 0)),
        'B': ((np.pi, np.pi, 0), (0, 1, 1), (1, 0, 1)),
        'C': ((0, np.pi, np.pi), (1, 0, 1), (1, 1, 0))}

def crit_points(m):
    """All complex critical points of M = -x^2y^2/2 + a x^2 + b xy + c y^2 - l1 x - l2 y.
    grad: -x y^2 + 2a x + b y - l1 = 0 ;  -x^2 y + b x + 2c y - l2 = 0.
    From the first: x = (l1 - b y)/(2a - y^2). Substitute -> quintic in y."""
    a, b, c, l1, l2 = m['a'], m['b'], m['c'], m['l1'], m['l2']
    Y = np.polynomial.Polynomial([0, 1])
    N = l1 - b*Y                  # x = N / D
    D = 2*a - Y**2
    poly = -(N**2)*Y + b*N*D + (2*c*Y - l2)*D**2      # (second eq) * D^2
    roots = poly.roots()
    pts = []
    for y in roots:
        Dy = 2*a - y*y
        if abs(Dy) < 1e-14: continue
        x = (l1 - b*y)/Dy
        pts.append((x, y))
    return pts

def hess_det(m, x, y):
    a, b, c = m['a'], m['b'], m['c']
    Mxx = -y*y + 2*a; Myy = -x*x + 2*c; Mxy = -2*x*y + b
    return Mxx*Myy - Mxy*Mxy

def real_count(m, tol=1e-9):
    pts = crit_points(m)
    re = [(p[0].real, p[1].real) for p in pts if abs(p[0].imag) < tol*(1+abs(p[0])) and abs(p[1].imag) < tol*(1+abs(p[1]))]
    return len(re), re, len(pts)

if __name__ == '__main__':
    b = np.array([1.0609, 1.0233, 1.0195, 0.9803, 0.9783, 0.9377]); P = np.array([0.0041, 0.00155, 0.00019])
    for base in [1.0, b.mean()]:
        d = b/base - 1; Ps = P/base
        print(f"base = {base:.6f}:  d = {np.round(d,5)},  P = {Ps}")
        for k, m in coeffs(d, Ps).items():
            n, re, tot = real_count(m)
            print(f"   crossing {k}: a={m['a']:+.5f} b={m['b']:+.5f} c={m['c']:+.5f} l=({m['l1']:.5f},{m['l2']:.5f})"
                  f"  -> {n} real of {tot} critical points")
