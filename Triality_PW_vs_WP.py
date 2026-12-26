import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import sqrtm
from scipy.optimize import minimize

plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams['font.family'] = 'STIXGeneral'

km_to_iEV = 5.06773e9

# ───────────── parameters (from the MINOS/NOvA results note) ─────────────
EXPERIMENTS = {
    # MINOS-only best fit
    'MINOS': dict(L=735.0, rho=2.6, s23=0.6603, dm31=2.321e-3,
                  t12=np.arcsin(np.sqrt(0.310)), t13=np.arcsin(np.sqrt(0.0224)),
                  d12=7.39e-5, CP=0.0, sigma_x=6.551e-16, E=(0.461, 9.705),
                  bins=[0.461, 1, 1.5, 2, 3, 4, 6, 9.705]),
    # NOvA-only best fit
    'NOvA':  dict(L=810.0, rho=2.85, s23=0.5971, dm31=2.336e-3,
                  t12=np.arcsin(np.sqrt(0.307)), t13=np.arcsin(np.sqrt(0.0210)),
                  d12=7.53e-5, CP=0.82*np.pi, sigma_x=2.812e-16, E=(0.872, 4.5),
                  bins=[0.872, 1.25, 1.75, 2.25, 3, 3.75, 4.5]),
    # DUNE: combined-fit s23, dm31, sigma_x; CP and density are assumptions
    'DUNE':  dict(L=1300.0, rho=2.848, s23=0.6460, dm31=2.381e-3,
                  t12=np.arcsin(np.sqrt(0.307)), t13=np.arcsin(np.sqrt(0.0210)),
                  d12=7.53e-5, CP=-0.5*np.pi, sigma_x=3.728e-16, E=(0.5, 8.0),
                  bins=[0.5, 1, 1.5, 2, 3, 4, 5, 6, 8]),
}

# ───────────── model ─────────────
def U_matrix(p):
    t23 = np.arcsin(np.sqrt(p['s23']))
    s12, s23, s13 = np.sin(p['t12']), np.sin(t23), np.sin(p['t13'])
    c12, c23, c13 = np.cos(p['t12']), np.cos(t23), np.cos(p['t13'])
    eid = np.exp(1j*p['CP'])
    return np.array([
        [c12*c13,                    s12*c13,                    s13/eid],
        [-s12*c23 - c12*s23*s13*eid,  c12*c23 - s12*s23*s13*eid, s23*c13],
        [ s12*s23 - c12*c23*s13*eid, -c12*s23 - s12*c23*s13*eid, c23*c13]
    ], dtype=complex)

def rho_flavor(p, E_GeV, sigma_x):
    """3x3 density matrix (e, mu, tau) for an initial nu_mu."""
    E = E_GeV*1e9                                   # eV
    U = U_matrix(p)
    H = U @ np.diag([0.0, p['d12']/(2*E), p['dm31']/(2*E)]) @ U.conj().T
    H[0, 0] += 7.56e-14*p['rho']*0.5                # matter potential
    lam, W = np.linalg.eigh(H)
    L = p['L']*km_to_iEV
    dl = lam[:, None] - lam[None, :]
    D = np.exp(-1j*dl*L)
    if sigma_x is not None:                         # None = plane wave
        sig = sigma_x*1e-3*km_to_iEV
        D = D*np.exp(-(L*dl/(2*np.sqrt(2)*E*sig))**2)
    A = W*W[1, :].conj()
    return A @ D @ A.conj().T

# ───────────── tangle and triality ─────────────
def qfi_tangle(rho):
    """tau = F_Q[rho, Pi_mu]."""
    g, v = np.linalg.eigh(rho)
    g = np.clip(g, 0, None)
    q = np.abs(v[1, :])**2
    tau = 0.0
    for a in range(3):
        for b in range(a+1, 3):
            if g[a] + g[b] > 1e-12:
                tau += 4*(g[a]-g[b])**2/(g[a]+g[b])*q[a]*q[b]
    return tau

def triality(rho):
    """Returns P~^2, V~^2, (4/5)tau, (4/5)B^2."""
    Pe, Pm, Pt = np.real(np.diag(rho))
    F_et2 = abs(rho[0, 2])**2
    tau = qfi_tangle(rho)
    P1sq, V1sq = (1 - 2*Pm)**2, 0.0                          # mu mode, n=2
    P2sq = 4/3*(Pm**2 + Pe**2 + Pt**2 - 0.25)                # (e,tau), n=4
    V2sq = 8/3*F_et2
    B2 = 4*Pm*(1-Pm) + 2*(Pe*Pt - F_et2) - tau
    return np.array([0.4*P1sq + 0.6*P2sq, 0.4*V1sq + 0.6*V2sq,
                     0.8*tau, 0.8*B2])

# ───────────── numerical convex roof (independent check) ─────────────
N_STATES, N_STARTS, N_ENERGY, TOL = 5, 8, 30, 1e-5

def average_tangle(x, M):
    n = 3*N_STATES
    Z = (x[:n] + 1j*x[n:]).reshape(N_STATES, 3)
    u, _, vh = np.linalg.svd(Z, full_matrices=False)
    psi = M @ (u @ vh).conj().T                  # columns: sqrt(p_i) psi_i
    p = np.sum(np.abs(psi)**2, axis=0)
    ps = np.abs(psi[1, :])**2
    return np.sum(4*(ps - ps**2/np.maximum(p, 1e-14)))

def convex_roof_tangle(rho, seed=1):
    M = sqrtm(rho)
    if np.abs(M @ M.conj().T - rho).max() > 1e-7:
        raise RuntimeError('matrix square root inaccurate')
    rng = np.random.default_rng(seed)
    return min(minimize(average_tangle, rng.normal(size=6*N_STATES), args=(M,),
                        method='BFGS', options={'gtol': 1e-8}).fun
               for _ in range(N_STARTS))

# ───────────── probability + triality plots ─────────────
for name, p in EXPERIMENTS.items():
    E = np.linspace(*p['E'], 1000)
    rhos = [rho_flavor(p, e, p['sigma_x']) for e in E]
    rhos_pw = [rho_flavor(p, e, None) for e in E]
    prob = np.array([np.real(np.diag(r)) for r in rhos])
    prob_pw = np.array([np.real(np.diag(r)) for r in rhos_pw])
    tri = np.array([triality(r) for r in rhos])
    tri_pw = np.array([triality(r) for r in rhos_pw])
    assert np.allclose(tri.sum(axis=1), 1)

    fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 7), sharex=True,
                                 gridspec_kw={'hspace': 0.06})
    for i, (lab, col) in enumerate([(r'$P_{\mu e}$', 'tab:green'),
                                    (r'$P_{\mu\mu}$', 'tab:blue'),
                                    (r'$P_{\mu\tau}$', 'tab:red')]):
        a1.plot(E, prob[:, i], color=col, lw=1.8, label=lab)
        a1.plot(E, prob_pw[:, i], color=col, lw=1, ls=':', alpha=0.7)
    a1.set_ylabel('Probability')
    a1.set_ylim(0, 1.05)
    a1.set_title(rf"{name}: $L={p['L']:.0f}$ km, $\sigma_x={p['sigma_x']:.3e}$ m "
                 "(dotted: plane wave)")
    a1.legend(ncol=3, fontsize=9)

    labels = [r'$\widetilde{P^2}$', r'$\widetilde{V^2}$',
              r'$\frac{4}{5}\tau$', r'$\frac{4}{5}\mathcal{B}^2$']
    for i, (lab, col) in enumerate(zip(labels, ['tab:orange', 'tab:purple',
                                                'black', 'tab:brown'])):
        a2.plot(E, tri[:, i], color=col, lw=1.8, label=lab)
        a2.plot(E, tri_pw[:, i], color=col, lw=1.2, ls=':')
    a2.plot(E, tri.sum(axis=1), color='gray', ls='--', lw=1, label='Sum')
    a2.set_xlabel(r'$E_\nu$ (GeV)')
    a2.set_ylabel('Triality terms')
    a2.set_ylim(0, 1.3)
    a2.legend(ncol=5, fontsize=9, loc='upper center')
    plt.savefig(f'{name}_prob_triality.png', dpi=200, bbox_inches='tight')
    plt.show()

# ───────────── energy-bin averages (uniform in E) ─────────────
for name, p in EXPERIMENTS.items():
    print(f'\n{name}\n  bin (GeV)     Pmm_WP  Pmm_PW   P~2    V~2  tau_WP  tau_PW   B2')
    for lo, hi in zip(p['bins'][:-1], p['bins'][1:]):
        E = lo + (np.arange(2000) + 0.5)*(hi - lo)/2000
        wp = [rho_flavor(p, e, p['sigma_x']) for e in E]
        pw = [rho_flavor(p, e, None) for e in E]
        t = np.mean([triality(r) for r in wp], axis=0)
        t_pw = np.mean([triality(r) for r in pw], axis=0)
        pmm = np.mean([r[1, 1].real for r in wp])
        pmm_pw = np.mean([r[1, 1].real for r in pw])
        print(f'  {lo:5.3f}-{hi:5.3f}  {pmm:.3f}   {pmm_pw:.3f}  {t[0]:.3f}  {t[1]:.3f}  '
              f'{t[2]:.3f}   {t_pw[2]:.3f}  {t[3]:.3f}')

# ───────────── convex roof vs QFI ─────────────
fig, axes = plt.subplots(3, 2, figsize=(12, 10))
for row, (name, p) in zip(axes, EXPERIMENTS.items()):
    E_line = np.linspace(*p['E'], 500)
    line = [qfi_tangle(rho_flavor(p, e, p['sigma_x'])) for e in E_line]
    E_test = np.linspace(*p['E'], N_ENERGY)
    rhos = [rho_flavor(p, e, p['sigma_x']) for e in E_test]
    qfi = np.array([qfi_tangle(r) for r in rhos])
    roof = np.array([convex_roof_tangle(r) for r in rhos])
    diff = roof - qfi

    row[0].plot(E_line, line, 'k', label='QFI formula')
    row[0].plot(E_test, roof, 'o', ms=4, color='tab:red', label='Numerical convex roof')
    row[0].set_title(name)
    row[0].set_ylabel(r'$\tau_{\mu|e\tau}$')
    row[0].legend(fontsize=9)
    row[1].plot(E_test, diff, 'o-', ms=3)
    row[1].axhline(0, color='k', lw=0.8)
    row[1].set_title(f'{name}: convex roof - QFI')
    print(f'{name}: max |diff| = {np.abs(diff).max():.3e}',
          '(agrees)' if np.abs(diff).max() < TOL else '(DEVIATES)')

for ax in axes[-1]:
    ax.set_xlabel(r'$E_\nu$ (GeV)')
plt.tight_layout()
plt.savefig('convex_roof_vs_qfi.png', dpi=200)
plt.show()
