"""Predict all 20 solutions from the asymptotic theory, refine them in the full system, measure the
prediction error, and write certificate folders for given eps.

Prediction:  5 isolated flats (0,0,0), (pi,pi,pi), (pi,0,0), (0,pi,0), (0,0,pi);
             at crossing k: theta = theta*_k + sqrt(eps) (X v1 + Y v2) for the 5 critical points (X, Y) of M_k.
"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from models import coeffs, real_count, GEOM

beta = np.array([0.5, 0.52, 0.51, -0.49, -0.48, -0.5]); q = np.array([0.15, 0.15, 0.15])
E = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]

def F_J(th, b, P):
    t = np.concatenate([[0.0], th]); B = np.zeros((4,4))
    for (i,j),w in zip(E,b): B[i,j]=B[j,i]=w
    f = np.array([sum(B[i,j]*np.sin(t[i]-t[j]) for j in range(4) if j!=i) - P[i-1] for i in (1,2,3)])
    J = np.zeros((3,3))
    for i in (1,2,3):
        for j in range(4):
            if j==i: continue
            c = B[i,j]*np.cos(t[i]-t[j]); J[i-1,i-1]+=c
            if j: J[i-1,j-1]-=c
    return f, J

def newton(th, b, P):
    th = th.copy()
    for _ in range(60):
        f, J = F_J(th, b, P); dx = np.linalg.solve(J, f); th -= dx
        if np.abs(dx).max() < 1e-15: break
    return th

def predictions(eps):
    preds = [np.array(f, float) for f in [(0,0,0),(np.pi,np.pi,np.pi),(np.pi,0,0),(0,np.pi,0),(0,0,np.pi)]]
    for k, m in coeffs(beta, q).items():
        ts, v1, v2 = GEOM[k]
        n, re, tot = real_count(m)
        for X, Y in re:
            preds.append(np.array(ts) + np.sqrt(eps)*(X*np.array(v1) + Y*np.array(v2)))
    return preds

def run(eps, outdir=None):
    b = 1 + eps*beta; P = eps**1.5 * q
    sols, errs = [], []
    for p in predictions(eps):
        s = newton(p, b, P)
        d = (s - p + np.pi) % (2*np.pi) - np.pi
        errs.append(np.abs(d).max()); sols.append(s % (2*np.pi))
    # distinctness
    mind = min(np.abs(((sols[i]-sols[j]+np.pi)%(2*np.pi))-np.pi).max() for i in range(20) for j in range(i+1,20))
    if outdir:
        os.makedirs(outdir, exist_ok=True)
        with open(os.path.join(outdir,'params.txt'),'w') as fh:
            fh.write(' '.join(repr(float(x)) for x in np.concatenate([b, P])) + '\n')
        with open(os.path.join(outdir,'approx_solutions.txt'),'w') as fh:
            for s in sols: fh.write(' '.join(f'{x:.15f}' for x in s) + '\n')
    return max(errs[5:]), mind

if __name__ == '__main__':
    print("eps        max|theta - prediction| over crossing solutions   ratio to eps   min separation of the 20 refined solutions")
    for eps in [3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5]:
        e, md = run(eps)
        print(f"{eps:<10g} {e:.3e}                                   {e/eps:8.3f}      {md:.3e}")
    for eps, name in [(1e-3, '20_family_eps_1e-3'), (3e-3, '20_family_eps_3e-3')]:
        run(eps, outdir=os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'certificates', name))
