"""Exact verification that each local crossing model has 5 real, nondegenerate critical points.

Model at crossing k:  M(x,y) = -x^2 y^2/2 + a x^2 + b x y + c y^2 - l1 x - l2 y   (exact rationals)
Critical points:  M_x = -x y^2 + 2a x + b y - l1 = 0,   M_y = -x^2 y + b x + 2c y - l2 = 0.
Elimination: if D(y) = 2a - y^2 != 0 then x = (l1 - b y)/D(y), and y solves the quintic
    R(y) = -(l1 - b y)^2 y + b (l1 - b y) D(y) + (2c y - l2) D(y)^2 = 0.
Checks (all exact):
  1. R has degree 5 and 5 distinct real roots (Sturm count) -> 5 real critical points with D != 0;
  2. gcd(R, D) = 1, so D(y) != 0 at every root (the elimination is valid; no critical point has D = 0
     unless 2a - y^2 = 0 and l1 - b y = 0 simultaneously, which is also excluded by gcd(D, l1 - b y) = 1);
  3. the Hessian determinant, written over the common denominator D^2, has no common root with R
     (resultant != 0), so every critical point is nondegenerate;
  4. Bezout-type count: the system has at most 5 isolated complex critical points here, since every
     critical point has D != 0 (check 2) and is then determined by a root of R.
"""
import sympy as sp

y = sp.symbols('y')
R_ = sp.Rational
beta = [R_(1, 2), R_(13, 25), R_(51, 100), R_(-49, 100), R_(-12, 25), R_(-1, 2)]
q = [R_(3, 20)] * 3

def coeffs(d, P):
    d01, d02, d03, d12, d13, d23 = d
    P1, P2, P3 = P
    return {'A': dict(a=(d02-d03-d12+d13)/2, b=d02-d13, c=(-d01+d02+d13-d23)/2, l1=P2+P3, l2=P1+P2),
            'B': dict(a=(-d02+d03+d12-d13)/2, b=d03-d12, c=(-d01+d03+d12-d23)/2, l1=P2+P3, l2=P1+P3),
            'C': dict(a=(d01-d03-d12+d23)/2, b=d01-d23, c=(d01-d02-d13+d23)/2, l1=P1+P3, l2=P1+P2)}

all_ok = True
for name, m in coeffs(beta, q).items():
    a, b, c, l1, l2 = m['a'], m['b'], m['c'], m['l1'], m['l2']
    D = 2*a - y**2
    N = l1 - b*y
    R = sp.expand(-(N**2)*y + b*N*D + (2*c*y - l2)*D**2)
    Rp = sp.Poly(R, y)
    deg = Rp.degree()
    nreal = Rp.count_roots()                       # exact (Sturm), counts distinct real roots
    sqfree = sp.degree(sp.gcd(Rp, Rp.diff(y))) == 0
    gcdRD = sp.degree(sp.gcd(Rp, sp.Poly(D, y))) == 0
    gcdDN = sp.degree(sp.gcd(sp.Poly(D, y), sp.Poly(N, y))) == 0
    # Hessian: Mxx = -y^2 + 2a, Myy = -x^2 + 2c, Mxy = -2xy + b ; with x = N/D multiply by D^2
    xN = N
    H = sp.expand((-y**2 + 2*a)*(-(xN**2) + 2*c*D**2) - (-2*xN*y + b*D)**2)
    res = sp.resultant(R, H, y)
    ok = deg == 5 and nreal == 5 and sqfree and gcdRD and gcdDN and res != 0
    all_ok &= ok
    print(f"crossing {name}: a={a}, b={b}, c={c}, l=({l1},{l2})")
    print(f"   quintic degree {deg}, distinct real roots {nreal}, squarefree {sqfree}, gcd(R,D)=1 {gcdRD}, "
          f"gcd(D,N)=1 {gcdDN}, resultant(R,Hess) != 0 {res != 0}  ->  {'OK' if ok else 'FAIL'}")
    for r in sp.Poly(R, y).real_roots():
        yv = sp.N(r, 15); xv = sp.N(N.subs(y, r)/D.subs(y, r), 15)
        print(f"      critical point (x, y) = ({float(xv):+.6f}, {float(yv):+.6f})")
print("\nALL CROSSINGS VERIFIED" if all_ok else "\nVERIFICATION FAILED")
