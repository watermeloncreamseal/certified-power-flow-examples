"""Build benchmark power-flow cases from the certified examples.

Each certificate folder holds params.txt (edge susceptances in lexicographic order, then injections, per unit)
and approx_solutions.txt (all real solutions, angles in radians, buses 1..n-1; bus 0 is the slack at angle 0).

Mapping to a standard power-flow model (100 MVA base):
  - every pair (i, j) with b_ij != 0 becomes a lossless branch with r = 0, x = 1/b_ij (p.u.), no charging;
  - bus 0 is the slack (|V| = 1, angle 0); every other bus is PV with |V| = 1 and P_gen = 100 * P_i MW;
  - reactive limits are unbounded, there are no loads or shunts.
Then P_i = sum_j |V_i||V_j| B_ij sin(theta_i - theta_j) with B_ij = 1/x_ij = b_ij, exactly our equations.

Writes, per case: <name>.m (MATPOWER), <name>.json (pandapower), <name>_solutions.csv (certified angles, degrees).
"""
import json, math, os, sys
import numpy as np
import pandapower as pp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'benchmark', 'cases')
CASES = [  # (name, certificate folder, description)
    ('pf4_all20_injections', 'certificates/20_positive_injections', '4-bus complete, inductive lines, small injections: all 20 solutions real'),
    ('pf4_family_eps1e-3', 'certificates/20_family_eps_1e-3', '4-bus analytic family at eps = 1e-3: all 20 solutions real'),
    ('pf4_family_eps3e-3', 'certificates/20_family_eps_3e-3', '4-bus analytic family at eps = 3e-3: all 20 solutions real'),
    ('pf4_18_zero_injection_inductive', 'certificates/18_positive', '4-bus complete, inductive lines, zero injection: 18 real of 20'),
    ('pf4_18_zero_injection_mixed', 'certificates/18_mixed_signs', '4-bus complete, mixed-sign lines, zero injection: 18 real of 20'),
    ('pf4_diamond_all16', 'certificates/16_diamond_K4_minus_edge', '4-bus with one line removed: all 16 solutions real'),
    ('pf5_46', 'five_bus/certificates/46_real', '5-bus complete: 46 real of 70'),
]
BASE = 100.0


def read_case(folder):
    p = [float(x) for x in open(os.path.join(ROOT, folder, 'params.txt')).read().split()]
    n = next(k for k in range(3, 12) if k * (k - 1) // 2 + k - 1 == len(p))
    ne = n * (n - 1) // 2
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    b = {e: w for e, w in zip(edges, p[:ne]) if w != 0.0}
    P = p[ne:]
    sols = [[float(x) for x in l.split()] for l in open(os.path.join(ROOT, folder, 'approx_solutions.txt')) if len(l.split()) == n - 1]
    return n, b, P, np.array(sols)


def write_matpower(name, desc, n, b, P):
    L = [f'function mpc = {name}', f'%% {desc}', '%% Lossless all-PV network; certified solution count in README.', "mpc.version = '2';", f'mpc.baseMVA = {BASE:g};',
         '%% bus_i type Pd Qd Gs Bs area Vm Va baseKV zone Vmax Vmin', 'mpc.bus = [']
    for i in range(n):
        L.append(f'\t{i+1}\t{3 if i == 0 else 2}\t0\t0\t0\t0\t1\t1\t0\t110\t1\t1.1\t0.9;')
    L += ['];', '%% bus Pg Qg Qmax Qmin Vg mBase status Pmax Pmin', 'mpc.gen = [']
    for i in range(n):
        pg = 0.0 if i == 0 else BASE * P[i - 1]
        L.append(f'\t{i+1}\t{pg:.12g}\t0\t9999\t-9999\t1\t{BASE:g}\t1\t9999\t-9999;')
    L += ['];', '%% fbus tbus r x b rateA rateB rateC ratio angle status angmin angmax', 'mpc.branch = [']
    for (i, j), w in b.items():
        L.append(f'\t{i+1}\t{j+1}\t0\t{1.0/w:.15g}\t0\t0\t0\t0\t0\t0\t1\t-360\t360;')
    L += ['];']
    open(os.path.join(OUT, name + '.m'), 'w').write('\n'.join(L) + '\n')


def make_pp(n, b, P):
    net = pp.create_empty_network(sn_mva=BASE)
    for i in range(n):
        pp.create_bus(net, vn_kv=110.0, name=f'bus{i}')
    pp.create_ext_grid(net, 0, vm_pu=1.0, va_degree=0.0)
    for i in range(1, n):
        pp.create_gen(net, i, p_mw=BASE * P[i - 1], vm_pu=1.0, max_q_mvar=9999, min_q_mvar=-9999)
    for (i, j), w in b.items():
        pp.create_impedance(net, i, j, rft_pu=0.0, xft_pu=1.0 / w, sn_mva=BASE)
    return net


def run_from(net, start_rad, algorithm='nr', max_iteration=30):
    init = np.concatenate([[0.0], np.degrees(start_rad)])
    try:
        pp.runpp(net, algorithm=algorithm, init_va_degree=init, init_vm_pu=np.ones(len(init)), calculate_voltage_angles=True,
                 max_iteration=max_iteration, tolerance_mva=1e-8, enforce_q_lims=False, numba=False)
    except Exception:
        return None, None
    return np.radians(net.res_bus.va_degree.values[1:]), net._ppc['iterations'] if '_ppc' in net and 'iterations' in net._ppc else None


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    index = []
    for name, folder, desc in CASES:
        n, b, P, sols = read_case(folder)
        write_matpower(name, desc, n, b, P)
        net = make_pp(n, b, P)
        pp.to_json(net, os.path.join(OUT, name + '.json'))
        np.savetxt(os.path.join(OUT, name + '_solutions.csv'), np.degrees(sols), delimiter=',', fmt='%.10f',
                   header=','.join(f'theta{k}_deg' for k in range(1, n)), comments='')
        # validation: pandapower started at each certified solution must stay there
        worst = 0.0; ok = 0
        for s in sols:
            th, _ = run_from(net, s)
            if th is None: continue
            d = np.abs((th - s + math.pi) % (2 * math.pi) - math.pi).max()
            worst = max(worst, d); ok += d < 1e-6
        index.append(dict(name=name, buses=n, lines=len(b), real_solutions=len(sols), description=desc))
        print(f'{name:36s} n={n} lines={len(b)} solutions={len(sols):2d}  pandapower stays at certified solution: {ok}/{len(sols)} (max drift {worst:.1e} rad)')
    json.dump(index, open(os.path.join(OUT, 'index.json'), 'w'), indent=1)
