# code1_chi2_fit.py
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import minimize
from scipy.special import xlogy

plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams['font.family'] = 'STIXGeneral'

MINOS_FILE = r"C:\Users\ASUS\Downloads\MINOS_Combined_Dataset-new.xlsx"
NOVA_FILE  = r"C:\Users\ASUS\Downloads\NOvA_combined (1).xlsx"

SMEAR     = True          # False reproduces the unsmeared fit
SIG_ALPHA = 0.05          # normalisation pull width (assumption)
DCHI2_90  = 2.71
KM        = 5.06773e9     # 1 km in eV^-1

# fixed parameters; res = sigma_E/E (ASSUMED, vary it)
PAR = {
    'MINOS': dict(L=735.0, rho=2.6, t12=np.deg2rad(33.82), t13=np.deg2rad(8.61),
                  d21=7.39e-5, cp=2*np.pi, res=0.15),
    'NOvA':  dict(L=810.0, rho=2.85, t12=np.arcsin(np.sqrt(0.307)),
                  t13=np.arcsin(np.sqrt(0.0210)), d21=7.53e-5, cp=0.82*np.pi, res=0.08),
}

# ── physics from first principles ──
def pmns(p, s23sq):
    s12, c12 = np.sin(p['t12']), np.cos(p['t12'])
    s13, c13 = np.sin(p['t13']), np.cos(p['t13'])
    s23, c23 = np.sqrt(s23sq), np.sqrt(1 - s23sq)
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]])
    R13 = np.array([[c13, 0, s13*np.exp(-1j*p['cp'])], [0, 1, 0],
                    [-s13*np.exp(1j*p['cp']), 0, c13]])
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]])
    return R23 @ R13 @ R12

def p_mumu(p, E_MeV, s23sq, dm31, sigma_x):
    """Time-averaged wave-packet P(mu->mu) in constant-density matter."""
    E = E_MeV*1e6                                            # eV
    U = pmns(p, s23sq)
    m = np.stack([0*E, p['d21']/(2*E), dm31/(2*E)], axis=1)
    H = (U*m[:, None, :]) @ U.conj().T
    H[:, 0, 0] += 7.56e-14*p['rho']*0.5                      # matter potential
    lam, W = np.linalg.eigh(H)
    L = p['L']*KM
    dl = lam[:, :, None] - lam[:, None, :]
    D = np.cos(dl*L)
    if sigma_x is not None:                                  # None = plane wave
        sig = sigma_x*1e-3*KM
        D = D*np.exp(-(L*dl/(2*np.sqrt(2)*E[:, None, None]*sig))**2)
    w = np.abs(W[:, 1, :])**2
    return np.einsum('nj,nk,njk->n', w, w, D)

# ── energy smearing ──
def kernel(E_reco, E_true, res):
    """Weight of each true energy for each reconstructed energy (flat flux)."""
    sig = res*E_true
    K = np.exp(-0.5*((E_reco[:, None] - E_true)/sig)**2)/sig*np.gradient(E_true)
    return K/K.sum(axis=1, keepdims=True)

def model(d, s23sq, dm31, sigma_x, E=None):
    p = PAR[d['name']]
    if not SMEAR:
        return p_mumu(p, d['E'] if E is None else E, s23sq, dm31, sigma_x)
    K = d['K'] if E is None else kernel(E, d['Et'], p['res'])
    return K @ p_mumu(p, d['Et'], s23sq, dm31, sigma_x)

# ── data ──
def make_data(name, x, y, up, lo):
    E = np.asarray(x, float)*1000
    y = np.asarray(y, float)
    up = np.clip(np.asarray(up, float), 1e-3, None)
    lo = np.clip(np.asarray(lo, float), 1e-3, None)
    sig = 0.5*(up + lo)
    res = PAR[name]['res']
    Et = np.geomspace(max(100, E.min()/(1 + 5*res)), E.max()/max(1 - 5*res, 0.25), 600)
    return dict(name=name, E=E, P=y, up=up, lo=lo, sig=sig, k=y/sig**2,
                Et=Et, K=kernel(E, Et, res))

dm = pd.read_excel(MINOS_FILE)
dm.columns = ['X', 'Y', 'Yup', 'Ylo']
dm = dm.dropna().sort_values('X')
dn = pd.read_excel(NOVA_FILE).iloc[:, [0, 1, 6, 7]].copy()
dn.columns = ['X', 'Y', 'up', 'lo']
dn = dn.apply(pd.to_numeric, errors='coerce').dropna().sort_values('X')

DATA = {'MINOS': make_data('MINOS', dm.X, dm.Y, dm.Yup - dm.Y, dm.Y - dm.Ylo),
        'NOvA':  make_data('NOvA', dn.X, dn.Y, dn.up, dn.lo)}

# ── chi-square ──
def chi2_one(d, s23sq, dm31, alpha, sigma_x):
    Nexp = (1 + alpha)*d['k']*np.clip(model(d, s23sq, dm31, sigma_x), 1e-6, None)
    Nobs = d['k']*d['P']
    return 2*np.sum(Nexp - Nobs + xlogy(Nobs, Nobs/Nexp)) + (alpha/SIG_ALPHA)**2

def chi2(theta, sigma_x, names):
    s23sq, dm31, alphas = theta[0], theta[1], theta[2:]
    if not (0.3 < s23sq < 0.7 and 1e-3 < dm31 < 4e-3 and np.all(np.abs(alphas) < 0.5)):
        return 1e10
    return sum(chi2_one(DATA[n], s23sq, dm31, a, sigma_x) for n, a in zip(names, alphas))

def minimise(sigma_x, names, start):
    steps = np.array([0.03, 1e-4] + [0.03]*len(names))
    x = np.array(start, float)
    for _ in range(2):                       # restart once to avoid a stuck simplex
        simplex = np.vstack([x, x + np.diag(steps)])
        r = minimize(chi2, x, args=(sigma_x, names), method='Nelder-Mead',
                     options={'initial_simplex': simplex, 'xatol': 1e-7,
                              'fatol': 1e-4, 'maxiter': 2500})
        x = r.x
    return r.fun, r.x

# ── scan sigma_x ──
grid = np.logspace(-18, -12, 50)
SETS = {'MINOS': ['MINOS'], 'NOvA': ['NOvA'], 'combined': ['MINOS', 'NOvA']}
R = {}
for key, names in SETS.items():
    print(f"\nFitting {key} ...")
    start = np.array([0.56, 2.45e-3] + [0.0]*len(names))
    c_pw, x_pw = minimise(None, names, start)

    prof = np.zeros(len(grid))
    pars = [None]*len(grid)
    x = x_pw
    for i in range(len(grid) - 1, -1, -1):   # large sigma_x to small
        trials = [minimise(grid[i], names, x), minimise(grid[i], names, start)]
        prof[i], x = min(trials, key=lambda t: t[0])
        pars[i] = x

    i = int(np.argmin(prof))
    cmin = min(prof[i], c_pw)
    wp_best = prof[i] < c_pw - 1e-3
    d = prof - cmin
    ok = d <= DCHI2_90
    low = float(grid[ok].min()) if ok.any() else None
    R[key] = dict(d=d, sx=float(grid[i]) if wp_best else None,
                  th=pars[i] if wp_best else x_pw, pw=x_pw, c=cmin,
                  dpw=c_pw - cmin, low=low)

    sx_txt = f"{grid[i]:.3e} m" if wp_best else "plane wave"
    low_txt = f"{low:.3e} m" if low is not None else "not found in the scan range"
    print(f"{key}: chi2_min = {cmin:.3f}, best sigma_x = {sx_txt}")
    print(f"  90% CL lower bound = {low_txt}, Delta chi2 (plane wave) = {c_pw - cmin:.3f}")
    print(f"  s23^2 = {R[key]['th'][0]:.4f}, dm31 = {R[key]['th'][1]:.4e}")

json.dump({k: dict(sigma_x=r['sx'], lower=r['low'], s23=float(r['th'][0]),
                   dm31=float(r['th'][1])) for k, r in R.items()},
          open('fit_results.json', 'w'), indent=2)

# ── plot 1: Delta chi2 ──
plt.figure(figsize=(7.5, 5))
for key, col, ls in [('MINOS', 'tab:green', '--'), ('NOvA', 'tab:red', '-.'),
                     ('combined', 'blue', '-')]:
    plt.plot(grid, R[key]['d'], color=col, ls=ls, label=key)
plt.axhline(DCHI2_90, color='k', ls=':', label='90% CL')
plt.xscale('log'); plt.ylim(0, 10)
plt.xlabel(r'$\sigma_x$ (m)'); plt.ylabel(r'$\Delta\chi^2$')
plt.legend(); plt.tight_layout()
plt.savefig('chi2_profiles_smeared.png', dpi=200); plt.show()

# ── plot 2: data vs model (combined fit) ──
rc = R['combined']
if rc['sx'] is not None:
    wp_sx, wp_th, wp_lab = rc['sx'], rc['th'], 'Wave packet (best fit)'
else:
    wp_sx = rc['low']
    wp_th = rc['pw']
    wp_lab = 'Wave packet (90% CL lower bound)'

fig, ax = plt.subplots(2, 2, figsize=(13, 7), sharex='col',
                       gridspec_kw={'height_ratios': [3, 1], 'hspace': 0.05})
for j, name in enumerate(['MINOS', 'NOvA']):
    d = DATA[name]
    Ef = np.linspace(d['E'].min(), d['E'].max(), 400)
    ax[0, j].errorbar(d['E']/1000, d['P'], yerr=[d['lo'], d['up']], fmt='ko',
                      ms=4, capsize=2, label=name + ' data')
    for th, sx, col, lab, mk in [(rc['pw'], None, 'darkorange', 'Plane wave', 's'),
                                 (wp_th, wp_sx, 'blue', wp_lab, 'o')]:
        norm = 1 + th[2 + j]
        ax[0, j].plot(Ef/1000, norm*model(d, th[0], th[1], sx, Ef), color=col, label=lab)
        ax[1, j].plot(d['E']/1000, (d['P'] - norm*model(d, th[0], th[1], sx))/d['sig'],
                      mk, color=col, ms=4)
    ax[0, j].set_ylabel(r'$P_{\mu\mu}$'); ax[0, j].legend(fontsize=8)
    ax[1, j].axhline(0, color='k', lw=0.8)
    ax[1, j].set_xlabel(r'$E_{\rm reco}$ (GeV)'); ax[1, j].set_ylabel('pull')
plt.savefig('data_vs_model_smeared.png', dpi=200, bbox_inches='tight'); plt.show()
