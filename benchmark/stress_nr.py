"""Newton-Raphson stress test on the benchmark cases (pandapower).

For each case: flat start, DC start, and N random starting angles (uniform on the torus).
Records convergence rate, which certified solutions are reached (matched within min(1e-3, 0.4 x minimum solution spacing) rad,
since the solver stops at a residual of about 1e-8 and ill-conditioned solutions are then located to only ~1e-4 rad), the Morse index of each
solution reached, how many random starts were needed to see each solution, and any converged point that is NOT
in the certified list (that would be a missed solution: none expected).
usage: python3 stress_nr.py ALGORITHM N OUTFILE      (ALGORITHM: nr | iwamoto_nr)
"""
import json, math, os, sys, warnings
import numpy as np
import pandapower as pp
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from build_cases import CASES, read_case, make_pp

def jac(n, b, th):
    t = np.concatenate([[0.0], th]); J = np.zeros((n - 1, n - 1))
    for (i, j), w in b.items():
        c = w * math.cos(t[i] - t[j])
        for p, q in ((i, j), (j, i)):
            if p >= 1:
                J[p - 1, p - 1] += c
                if q >= 1: J[p - 1, q - 1] -= c
    return J

TOL = [1e-6]
def match(th, sols):
    d = np.abs((sols - th + math.pi) % (2 * math.pi) - math.pi).max(axis=1)
    k = int(d.argmin()); return k if d[k] < TOL[0] else -1

def solve(net, init_rad, algorithm, init_mode=None):
    try:
        if init_mode:
            pp.runpp(net, algorithm=algorithm, init=init_mode, calculate_voltage_angles=True, max_iteration=30,
                     tolerance_mva=1e-8, enforce_q_lims=False, numba=False)
        else:
            init = np.concatenate([[0.0], np.degrees(init_rad)])
            pp.runpp(net, algorithm=algorithm, init_va_degree=init, init_vm_pu=np.ones(len(init)),
                     calculate_voltage_angles=True, max_iteration=30, tolerance_mva=1e-8, enforce_q_lims=False, numba=False)
    except Exception:
        return None
    if not net.converged: return None
    vm = net.res_bus.vm_pu.values
    if np.abs(vm - 1).max() > 1e-6: return None
    return np.radians(net.res_bus.va_degree.values[1:]) % (2 * math.pi)

if __name__ == '__main__':
    alg, N, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    rng = np.random.default_rng(2026)
    results = []
    for name, folder, desc in CASES:
        n, b, P, sols = read_case(folder)
        sols = sols % (2 * math.pi)
        sep = min(np.abs((sols[i] - sols[j] + math.pi) % (2 * math.pi) - math.pi).max() for i in range(len(sols)) for j in range(i + 1, len(sols)))
        TOL[0] = min(1e-3, 0.4 * sep)
        idx = [int((np.linalg.eigvalsh(jac(n, b, s)) < 0).sum()) for s in sols]
        net = make_pp(n, b, P)
        rec = dict(case=name, algorithm=alg, certified=len(sols), morse_index_counts=[idx.count(k) for k in range(n)])
        for mode in ('flat', 'dc'):
            th = solve(net, None, alg, init_mode=mode)
            k = match(th, sols) if th is not None else None
            rec[f'{mode}_start'] = 'no convergence' if th is None else (f'solution {k} (index {idx[k]})' if k >= 0 else 'UNCERTIFIED SOLUTION')
        hits = np.zeros(len(sols), int); first = [None] * len(sols); conv = 0; extra = []
        for t in range(N):
            th = solve(net, rng.uniform(0, 2 * math.pi, n - 1), alg)
            if th is None: continue
            conv += 1; k = match(th, sols)
            if k < 0:
                extra.append(th.tolist()); continue
            hits[k] += 1
            if first[k] is None: first[k] = t + 1
        found = int((hits > 0).sum())
        rec.update(random_starts=N, converged=conv, distinct_found=found, never_found=int(len(sols) - found),
                   never_found_indices=[idx[k] for k in range(len(sols)) if hits[k] == 0],
                   starts_to_find_all=(max(first) if found == len(sols) else None),
                   share_of_hits_on_stable=float(sum(hits[k] for k in range(len(sols)) if idx[k] == 0) / max(conv, 1)),
                   rarest_found_hits=int(min(h for h in hits if h > 0)) if found else 0,
                   uncertified_converged=len(extra))
        results.append(rec); print(json.dumps(rec), flush=True)
    json.dump(results, open(out, 'w'), indent=1)
