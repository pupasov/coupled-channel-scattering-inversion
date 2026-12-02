"""Export the 3S1-3D1 results of the nninv code to site/data/sd.json.

Run from the nninv directory (the code archive shared with this site):
    python3 ../site/tools/build_data.py
It reads results/*.npy, results/J1_*.json/.npz written by run_paper_3S1.py and
run_sector.py, recomputes the numerical eigenphases of the PRL potentials,
and solves for the deuteron wave functions.

Phase-shift data: NN-OnLine (https://nn-online.org), PWA93 [Stoks et al.,
PRC 48, 792 (1993)], Reid93/NijmI/NijmII [Stoks et al., PRC 49, 2950 (1994)].
"""
import sys, os, json
import numpy as np
sys.path.insert(0, '.')
from nndata import load, TLAB
from scattering import Grid, k_of_tlab, reid_V, TWO_MU
from inversion import check_phases, eps_bar, wrapdiff
import susy1
from scipy.linalg import eigh

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'sd.json')
D = load()
B_D = 2.224575  # MeV

# export grids
R_OUT = np.unique(np.concatenate([np.linspace(0.05, 1.0, 96), np.linspace(1.0, 4.0, 121),
                                  np.linspace(4.0, 12.0, 81)]))
T_DENSE = np.concatenate([np.linspace(0.2, 10, 50), np.linspace(10.5, 350, 140)])
K_DENSE = k_of_tlab(T_DENSE)
K_DATA = k_of_tlab(TLAB)


def rnd(a, n=5):
    return [float('%.*g' % (n, x)) for x in np.asarray(a, float)]


def pot_MeV(r, V, rr=R_OUT):
    """V (fm^-2, with centrifugal terms 0 and 6/r^2) -> V11, V22-6/r^2, V12 in MeV."""
    out = {}
    for key, (i, j), cent in [('V11', (0, 0), 0.0), ('V22', (1, 1), 6.0), ('V12', (0, 1), 0.0)]:
        v = (V[:, i, j] - cent / r ** 2) / TWO_MU
        out[key] = rnd(np.interp(rr, r, v), 5)
    return out


def deuteron(r, V, h=0.01, rmax=20.0):
    rr = np.arange(h, rmax + h / 2, h)
    Vi = np.stack([[np.interp(rr, r, V[:, a, b]) for b in range(2)] for a in range(2)], -1).transpose(1, 0, 2)
    n = len(rr)
    T = (np.diag(2 * np.ones(n)) - np.diag(np.ones(n - 1), 1) - np.diag(np.ones(n - 1), -1)) / h ** 2
    H = np.block([[T + np.diag(Vi[:, 0, 0]), np.diag(Vi[:, 0, 1])],
                  [np.diag(Vi[:, 1, 0]), T + np.diag(Vi[:, 1, 1])]])
    w, v = eigh(H, subset_by_index=(0, 0))
    u, ww = v[:n, 0], v[n:, 0]
    nrm = np.sqrt(np.sum(u ** 2 + ww ** 2) * h)
    u, ww = u / nrm, ww / nrm
    i8 = np.argmin(abs(rr - 8.0))
    if u[i8] < 0:
        u, ww = -u, -ww
    m = rr <= 15.0 + 1e-9
    sel = np.arange(0, m.sum(), 5)
    return dict(E_MeV=float(w[0] / TWO_MU), PD=float(np.sum(ww ** 2) * h),
                r=rnd(rr[sel], 4), u=rnd(u[sel], 4), w=rnd(ww[sel], 4))


def phases_dense(poles_s, poles_d, ER, EI):
    d1 = np.mod(susy1.phase(K_DENSE, poles_s), np.pi)
    d2 = wrapdiff(susy1.phase(K_DENSE, poles_d), 0.0)
    ep = eps_bar(K_DENSE, ER, EI)
    return dict(d1=rnd(np.degrees(d1)), d2=rnd(np.degrees(d2)), eps=rnd(np.degrees(ep)))


def phases_num(a1, a2, ep):
    return dict(d1=rnd(np.degrees(np.mod(a1, np.pi))), d2=rnd(np.degrees(wrapdiff(a2, 0.0))), eps=rnd(np.degrees(ep)))


def rms(a, b):
    return float(np.sqrt(np.mean((np.asarray(a) - np.asarray(b)) ** 2)))


sols = []
# ---- PRL 2011 reproduction
r = np.load('results/paper_r.npy'); g = Grid(0.005, 25.0)
assert np.allclose(r, g.r)
V0 = np.load('results/paper_V0.npy')
S_POLES = [0.23154, -0.45146, 0.43654, 1.6818, 2.3106]
D_POLES = [-0.36719, -0.54420, 0.34828, 0.71766, 3.3758]
TABLE = {1: ([-0.1463], [6.372e-3]), 2: ([-0.1430, -2.191], [5.864e-3, 49.85e-3]),
         3: ([-0.1590, -4.004, 0.0], [8.153e-3, -3.107, 9.443])}
paper_eps = json.load(open('results/paper_eps.json'))
for P, (ER, EI) in TABLE.items():
    V = np.load('results/paper_V_P%d.npy' % P)
    print('PRL P=%d: numerical phases ...' % P, flush=True)
    a1, a2, ep = check_phases(g, V, (0, 2), K_DATA)
    f1, f2, fe = susy1.phase(K_DATA, S_POLES), susy1.phase(K_DATA, D_POLES), eps_bar(K_DATA, ER, EI)
    mk = abs(wrapdiff(f1, f2)) > np.radians(0.05)
    chk = dict(low=float(np.degrees(np.max(abs(wrapdiff(a1, f1))))), up=float(np.degrees(np.max(abs(wrapdiff(a2, f2))))),
               eps=float(np.degrees(np.max(abs(ep - fe)[mk]))))
    sols.append(dict(
        id='prl-P%d' % P, group='PRL 2011 (published parameters)',
        label='PRL 2011, %d EPP step%s' % (P, '' if P == 1 else 's'),
        target='Reid93', nu=[1, 3], nfree=None,
        poles_s=S_POLES, poles_d=D_POLES, funcs_s=['J', 'J', 'R', 'R', 'R'], funcs_d=['J', 'J', 'R', 'R', 'R'],
        bound_s=[0.23154], ER=ER, EI=EI,
        dense=phases_dense(S_POLES, D_POLES, ER, EI), num=phases_num(a1, a2, ep),
        pot=pot_MeV(r, V), pot0=pot_MeV(r, V0), deut=deuteron(r, V),
        eta=float(paper_eps[str(P)]['eta']), check=chk))

# ---- inversions of this work (budget / econ), J = 1
for model in ('Reid93', 'PWA93'):
    for pick in ('budget', 'econ'):
        tag = 'J1_%s_%s' % (model, pick)
        if not os.path.exists('results/%s.json' % tag):
            continue
        js = json.load(open('results/%s.json' % tag)); z = np.load('results/%s.npz' % tag)
        rr = z['r']
        ps, pd = js['poles_low'], js['poles_up']
        num = z['num']
        sols.append(dict(
            id='%s-%s' % (model.lower(), pick), group='This work: fit to %s' % model,
            label='%s fit, %s (%d free parameters)' % (model, 'within Reid93 budget' if pick == 'budget' else 'economical', js['nfree']),
            target=model, nu=js['nu'], nfree=js['nfree'], budget=js['budget'],
            poles_s=ps, poles_d=pd, funcs_s=[f[0] for f in js['funcs_low']], funcs_d=[f[0] for f in js['funcs_up']],
            bound_s=js['fixed_bound'], ER=js['ER'], EI=js['EI'],
            dense=phases_dense(ps, pd, js['ER'], js['EI']), num=phases_num(num[0], num[1], num[2]),
            pot=pot_MeV(rr, z['V']), pot0=pot_MeV(rr, z['V0']), deut=deuteron(rr, z['V']),
            eta=js.get('eta_num'), rms_fit=js['rms_fit'], check=js['num_vs_formula_maxdeg']))

# PRL free-parameter count: (5 - 0 - 1 fixed) + (5 - 2) + 2P  [threshold conditions + fixed B]
for s in sols:
    if s['id'].startswith('prl'):
        P = len(s['ER']); s['nfree'] = 4 + 3 + 2 * P

# rms against the target model (numerical phases, data grid)
for s in sols:
    tgt = s['target']
    s['rms'] = dict(d1=rms(s['num']['d1'], D['3S1'][tgt]), d2=rms(s['num']['d2'], D['3D1'][tgt]),
                    eps=rms(s['num']['eps'], D['E1'][tgt]))
    print(s['id'], 'rms', {a: round(b, 3) for a, b in s['rms'].items()}, 'E_d', round(s['deut']['E_MeV'], 4),
          'PD', round(100 * s['deut']['PD'], 2), '%', 'eta', s['eta'])

# Reid93 reference
gR = Grid(0.005, 25.0); VR = reid_V(gR, 1)
reid = dict(pot=pot_MeV(gR.r, VR), deut=deuteron(gR.r, VR), eta=0.02514)
print('Reid93 E_d %.4f  PD %.2f%%' % (reid['deut']['E_MeV'], 100 * reid['deut']['PD']))

data = {m: dict(d1=rnd(D['3S1'][m]), d2=rnd(D['3D1'][m]), eps=rnd(D['E1'][m]))
        for m in ('PWA93', 'Reid93', 'NijmI', 'NijmII')}
out = dict(
    units=dict(T='MeV (lab)', phase='deg (Blatt-Biedenharn eigenphases)', r='fm', V='MeV', u='fm^-1/2'),
    source='NN-OnLine, https://nn-online.org',
    tlab=rnd(TLAB), tdense=rnd(T_DENSE, 5), kdata=rnd(K_DATA, 6), kdense=rnd(K_DENSE, 6), two_mu=TWO_MU, r=rnd(R_OUT, 4),
    data=data, reid=reid, solutions=sols)
json.dump(out, open(OUT, 'w'), separators=(',', ':'))
print('wrote', OUT, os.path.getsize(OUT) // 1024, 'kB')
