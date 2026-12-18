"""Local models of the lossless 4-bus power flow near the degenerate point b_ij = 1, P = 0.

Energy (bus 0 = slack, theta_0 = 0):   E = -sum_{i<j} b_ij cos(th_i - th_j) - sum_i P_i th_i
Perturbation: b = 1 + eps*beta,  P = eps^{3/2} q.   Scaling near a crossing: th = th* + eps^{1/2}(X v1 + Y v2).
Leading term (order eps^2) of E restricted to the kernel plane:  M(X,Y) = E0_4 + E1_2 + linear(q).
"""
import sympy as sp

X, Y, s = sp.symbols('X Y s', real=True)
b = {e: sp.Symbol(f'beta{e[0]}{e[1]}', real=True) for e in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]}
q = [None] + [sp.Symbol(f'q{i}', real=True) for i in (1,2,3)]
pi = sp.pi

# crossings and the two lines through each (directions of the circles C_k in theta-space)
v = {1: (0,1,1), 2: (1,0,1), 3: (1,1,0)}          # C1: (pi, f, f+pi), C2: (f, pi, f+pi), C3: (f, f+pi, pi)
crossings = {'A': ((pi,0,pi), 1, 3), 'B': ((pi,pi,0), 1, 2), 'C': ((0,pi,pi), 2, 3)}

def energy(th, w):
    t = [0] + list(th)
    return -sum(w[e]*sp.cos(t[e[0]]-t[e[1]]) for e in w)

ones = {e: 1 for e in b}
models = {}
for name, (ts, k1, k2) in crossings.items():
    th = [ts[i] + s*(X*v[k1][i] + Y*v[k2][i]) for i in range(3)]
    E0 = sp.series(energy(th, ones), s, 0, 5).removeO()
    E1 = sp.series(energy(th, b), s, 0, 3).removeO()
    lin = -sum(q[i+1]*(X*v[k1][i] + Y*v[k2][i]) for i in range(3))
    E0_4 = sp.expand(E0.coeff(s, 4)); E0_2 = sp.expand(E0.coeff(s, 2)); E1_2 = sp.expand(E1.coeff(s, 2))
    assert sp.simplify(E0_2) == 0, "plane is not the kernel"
    M = sp.expand(E0_4 + E1_2 + lin)
    models[name] = M
    print(f"Crossing {name} at theta* = {ts}, lines C{k1} (dir {v[k1]}) and C{k2} (dir {v[k2]})")
    print("   E0 quartic on plane:", sp.factor(E0_4))
    print("   M =", sp.collect(M, [X**2*Y**2, X**2, Y**2, X*Y, X, Y]))

# transverse Hessian eigenvalue at each crossing and Hessians at the 8 flat points (b = 1)
th1, th2, th3 = sp.symbols('t1 t2 t3', real=True)
E = energy((th1, th2, th3), ones)
H = sp.hessian(E, (th1, th2, th3))
import itertools
print("\nHessian eigenvalues at the 8 flat points (b=1, P=0):")
for f in itertools.product([0, pi], repeat=3):
    Hf = H.subs({th1: f[0], th2: f[1], th3: f[2]})
    ev = sorted([sp.nsimplify(e) for e in Hf.eigenvals(multiple=True)])
    print(f"   {tuple('0' if x == 0 else 'pi' for x in f)}: {ev}")



