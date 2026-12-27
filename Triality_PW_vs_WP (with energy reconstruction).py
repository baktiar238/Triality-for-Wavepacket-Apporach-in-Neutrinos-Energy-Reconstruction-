# code2_triality_tangle.py
import json
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import sqrtm
from scipy.optimize import minimize
from scipy.special import erf

plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams['font.family'] = 'STIXGeneral'
KM = 5.06773e9
FIT = json.load(open('fit_results.json'))

nova = dict(t12=np.arcsin(np.sqrt(0.307)), t13=np.arcsin(np.sqrt(0.0210)), d21=7.53e-5)
EXP = {
    'MINOS': dict(L=735.0, rho=2.6, t12=np.deg2rad(33.82), t13=np.deg2rad(8.61),
                  d21=7.39e-5, cp=2*np.pi, res=0.15, fit='MINOS', E=(0.461, 9.705),
                  bins=[0.461, 1, 1.5, 2, 3, 4, 6, 9.705]),
    'NOvA':  dict(L=810.0, rho=2.85, cp=0.82*np.pi, res=0.08, fit='NOvA', E=(0.872, 4.5),
                  bins=[0.872, 1.25, 1.75, 2.25, 3, 3.75, 4.5], **nova),
    'DUNE':  dict(L=1300.0, rho=2.848, cp=-0.5*np.pi, res=0.14, fit='combined', E=(0.5, 8.0),
                  bins=[0.5, 1, 1.5, 2, 3, 4, 5, 6, 8], **nova),
}

# ── density matrix from first principles ──
def pmns(p, s23sq):
    s12, c12 = np.sin(p['t12']), np.cos(p['t12'])
    s13, c13 = np.sin(p['t13']), np.cos(p['t13'])
    s23, c23 = np.sqrt(s23sq), np.sqrt(1 - s23sq)
    R23 = np.array([[1, 0, 0], [0, c23, s23], [0, -s23, c23]])
    R13 = np.array([[c13, 0, s13*np.exp(-1j*p['cp'])], [0, 1, 0],
                    [-s13*np.exp(1j*p['cp']), 0, c13]])
    R12 = np.array([[c12, s12, 0], [-s12, c12, 0], [0, 0, 1]])
    return R23 @ R13 @ R12

def rho_stack(p, E_GeV, s23sq, dm31, sigma_x):
    """3x3 density matrices (e, mu, tau) for an initial nu_mu."""
    E = E_GeV*1e9
    U = pmns(p, s23sq)
    m = np.stack([0*E, p['d21']/(2*E), dm31/(2*E)], axis=1)
    H = (U*m[:, None, :]) @ U.conj().T
    H[:, 0, 0] += 7.56e-14*p['rho']*0.5
    lam, W = np.linalg.eigh(H)
    L = p['L']*KM
    dl = lam[:, :, None] - lam[:, None, :]
    D = np.exp(-1j*dl*L)
    if sigma_x is not None:
        sig = sigma_x*1e-3*KM
        D = D*np.exp(-(L*dl/(2*np.sqrt(2)*E[:, None, None]*sig))**2)
    A = W*W[:, 1:2, :].conj()
    return A @ D @ A.conj().transpose(0, 2, 1)

# ── tangle from QFI ──
def tangle(rho):
    """tau = F_Q[rho, Pi_mu]."""
    r, v = np.linalg.eigh(rho)
    r = np.clip(r, 0, None)
    q = np.abs(v[:, 1, :])**2
    tau = np.zeros(len(rho))
    for a, b in [(0, 1), (0, 2), (1, 2)]:
        den = r[:, a] + r[:, b]
        good = den > 1e-12
        tau[good] += 4*(r[good, a] - r[good, b])**2/den[good]*q[good, a]*q[good, b]
    return tau

def quantities(rho):
    """columns: Pe Pmu Ptau | P2 V2 4tau/5 4B2/5 | tau M1 M2 B2^2."""
    Pe, Pm, Pt = [rho[:, i, i].real for i in range(3)]
    Fet = np.abs(rho[:, 0, 2])**2
    tau = tangle(rho)
    P2 = 0.4*(1 - 2*Pm)**2 + 0.6*4/3*(Pe**2 + Pm**2 + Pt**2 - 0.25)
    V2 = 0.6*8/3*Fet
    B = 4*Pm*(1 - Pm) + 2*(Pe*Pt - Fet) - tau
    M1 = 8/3*(Pe*Pm + Pe*Pt + Pm*Pt - Fet)
    M2 = 4*Pm*(1 - Pm)
    return np.column_stack([Pe, Pm, Pt, P2, V2, 0.8*tau, 0.8*B, tau, M1, M2, M2 - tau])

# ── smearing ──
def point_kernel(Er, Et, res):
    sig = res*Et
    K = np.exp(-0.5*((Er[:, None] - Et)/sig)**2)/sig*np.gradient(Et)
    return K/K.sum(axis=1, keepdims=True)

def bin_kernel(bins, Et, res):
    s = np.sqrt(2)*res*Et
    K = np.array([0.5*(erf((hi - Et)/s) - erf((lo - Et)/s))
                  for lo, hi in zip(bins[:-1], bins[1:])])*np.gradient(Et)
    return K/K.sum(axis=1, keepdims=True)

# ── plots ──
def panel(ax, Er, wp, pw, cols):
    for i, lab, col in cols:
        ax.plot(Er, wp[:, i], color=col, label=lab)
        ax.plot(Er, pw[:, i], color=col, ls=':', lw=1)
    ax.legend(ncol=4, fontsize=9)

for name, p in EXP.items():
    f = FIT[p['fit']]
    sx = f['sigma_x'] if f['sigma_x'] is not None else f['lower']
    tag = 'best fit' if f['sigma_x'] is not None else '90% CL lower bound'
    lo, hi = p['E']
    Et = np.geomspace(max(0.1, lo/(1 + 5*p['res'])), hi/max(1 - 5*p['res'], 0.25), 3000)
    Er = np.linspace(lo, hi, 800)
    X = quantities(rho_stack(p, Et, f['s23'], f['dm31'], sx))
    Y = quantities(rho_stack(p, Et, f['s23'], f['dm31'], None))
    K = point_kernel(Er, Et, p['res'])
    S, Spw = K @ X, K @ Y
    assert np.allclose(S[:, 3:7].sum(axis=1), 1)

    fig, ax = plt.subplots(3, 1, figsize=(8, 10), sharex=True)
    panel(ax[0], Er, S, Spw, [(0, r'$P_{\mu e}$', 'tab:green'),
                              (1, r'$P_{\mu\mu}$', 'tab:blue'),
                              (2, r'$P_{\mu\tau}$', 'tab:red')])
    panel(ax[1], Er, S, Spw, [(3, r'$\widetilde{P^2}$', 'tab:orange'),
                              (4, r'$\widetilde{V^2}$', 'tab:purple'),
                              (5, r'$\frac{4}{5}\tau$', 'black'),
                              (6, r'$\frac{4}{5}\mathcal{B}^2$', 'tab:brown')])
    panel(ax[2], Er, S, Spw, [(7, r'$\tau$', 'black'),
                              (8, r'$\mathcal{M}_1^2$', 'tab:cyan'),
                              (9, r'$\mathcal{M}_2^2$', 'tab:pink'),
                              (10, r'$\mathcal{B}_2^2$', 'tab:brown')])
    ax[0].set_title(rf'{name}: $\sigma_x={sx:.2e}$ m ({tag}), dotted: plane wave')
    ax[0].set_ylabel('Probability'); ax[1].set_ylabel('Triality')
    ax[2].set_ylabel('Entanglement, mixedness')
    ax[2].set_xlabel(r'$E_{\rm reco}$ (GeV)')
    plt.savefig(f'{name}_triality_smeared.png', dpi=200, bbox_inches='tight'); plt.show()

    T = bin_kernel(p['bins'], Et, p['res']) @ X
    print(f'\n{name}\n  bin (GeV)     Pmm     P~2    V~2    tau    B~2')
    for (a, b), t in zip(zip(p['bins'][:-1], p['bins'][1:]), T):
        print(f'  {a:5.3f}-{b:5.3f}  {t[1]:.3f}  {t[3]:.3f}  {t[4]:.3f}  {t[7]:.3f}  {t[6]/0.8:.3f}')

# ── independent check: numerical convex roof ──
# done at TRUE energy, since the identity is a statement about the state itself
def avg_tangle(x, M):
    Z = (x[:15] + 1j*x[15:]).reshape(5, 3)
    u, _, vh = np.linalg.svd(Z, full_matrices=False)
    psi = M @ (u @ vh).conj().T
    w = np.sum(np.abs(psi)**2, axis=0)
    s = np.abs(psi[1])**2
    return np.sum(4*(s - s**2/np.maximum(w, 1e-14)))

def convex_roof(rho):
    M = sqrtm(rho)
    rng = np.random.default_rng(1)
    return min(minimize(avg_tangle, rng.normal(size=30), args=(M,), method='BFGS',
                        options={'gtol': 1e-8}).fun for _ in range(8))

fig, ax = plt.subplots(3, 1, figsize=(8, 9))
for axis, (name, p) in zip(ax, EXP.items()):
    f = FIT[p['fit']]
    sx = f['sigma_x'] if f['sigma_x'] is not None else f['lower']
    El, Ec = np.linspace(*p['E'], 500), np.linspace(*p['E'], 30)
    line = tangle(rho_stack(p, El, f['s23'], f['dm31'], sx))
    rhos = rho_stack(p, Ec, f['s23'], f['dm31'], sx)
    roof = np.array([convex_roof(r) for r in rhos])
    print(f'{name}: max |roof - QFI| = {np.abs(roof - tangle(rhos)).max():.2e}')
    axis.plot(El, line, 'k', label='QFI')
    axis.plot(Ec, roof, 'ro', ms=4, label='Convex roof')
    axis.set_title(name); axis.set_ylabel(r'$\tau_{\mu|e\tau}$'); axis.legend()
ax[-1].set_xlabel(r'$E_\nu$ (GeV)')
plt.tight_layout()
plt.savefig('convex_roof_vs_qfi.png', dpi=200); plt.show()
