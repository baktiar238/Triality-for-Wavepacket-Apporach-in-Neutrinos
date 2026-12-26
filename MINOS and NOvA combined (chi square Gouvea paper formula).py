import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import minimize

plt.rcParams['text.usetex'] = False
plt.rcParams['mathtext.fontset'] = 'stix'
plt.rcParams['font.family'] = 'STIXGeneral'

# ═══════════════════════════════════════════════════════════════════════════
# 0. SWITCHES
# ═══════════════════════════════════════════════════════════════════════════
SHARED_OSC  = True     # True : sin^2 th23 and dm31 common to MINOS+NOvA
                       # False: separate (th23, dm31) per experiment, only sigma_x is shared
SIG_ALPHA   = 0.05     # normalisation pull width per experiment (assumption)
USE_PENALTY = False    # external Gaussian priors on (sin^2 th23, dm31)
PEN_S23     = (0.57, 0.035)
PEN_DM31    = (2.41e-3 + 7.53e-5, 0.07e-3)
DCHI2_90    = 2.71     # 90% CL, 1 dof
EXCLUDE_NOVA_E_GEV = []            # e.g. [2.88] to drop a suspicious digitised point

km_to_iEV = 5.06773e9

# ═══════════════════════════════════════════════════════════════════════════
# 1. LOAD DATA
# ═══════════════════════════════════════════════════════════════════════════
def build_exp(name, X_GeV, P, eu, el, L, rho, t12, t13, d12, CP):
    E = np.asarray(X_GeV) * 1000.0                      # MeV
    P = np.asarray(P)
    eu = np.clip(np.asarray(eu), 1e-3, None)
    el = np.clip(np.asarray(el), 1e-3, None)
    sig = 0.5 * (eu + el)                               # symmetrised error
    k = P / sig**2                                      # pseudo-count factor
    return dict(name=name, E=E, P=P, eu=eu, el=el, sig=sig, k=k, N=k*P, n=len(E),
                L=L, L_iEV=L*km_to_iEV, V=7.56e-14*rho*0.5,
                t12=t12, t13=t13, d12=d12, CP=CP)

# --- MINOS ---
dm_ = pd.read_excel(r"C:\Users\ASUS\Downloads\MINOS_Combined_Dataset-new.xlsx")
dm_.columns = ['X', 'Y_Mean', 'Y_Upper', 'Y_Lower']
dm_ = dm_.dropna().sort_values('X').reset_index(drop=True)
MINOS = build_exp('MINOS', dm_['X'], dm_['Y_Mean'],
                  dm_['Y_Upper'] - dm_['Y_Mean'], dm_['Y_Mean'] - dm_['Y_Lower'],
                  L=735.0, rho=2.6,
                  t12=np.deg2rad(33.82), t13=np.deg2rad(8.61),
                  d12=7.39e-5, CP=np.deg2rad(360))

# --- NOvA (columns 0,1,6,7) ---
raw = pd.read_excel(r"C:\Users\ASUS\Downloads\NOvA_combined (1).xlsx")
dn = raw.iloc[:, [0, 1, 6, 7]].copy()
dn.columns = ['X', 'Y_Mean', 'Err_Up', 'Err_Lo']
dn = dn.apply(pd.to_numeric, errors='coerce').dropna().sort_values('X').reset_index(drop=True)
for e0 in EXCLUDE_NOVA_E_GEV:
    dn = dn[np.abs(dn['X'] - e0) > 0.02]
dn = dn.reset_index(drop=True)
NOVA = build_exp('NOvA', dn['X'], dn['Y_Mean'], dn['Err_Up'], dn['Err_Lo'],
                 L=810.0, rho=2.85,
                 t12=np.arcsin(np.sqrt(0.307)), t13=np.arcsin(np.sqrt(0.0210)),
                 d12=7.53e-5, CP=0.82*np.pi)

EXP = {'M': MINOS, 'N': NOVA}
print(f"MINOS: {MINOS['n']} pts, E = {MINOS['E'].min():.0f}-{MINOS['E'].max():.0f} MeV")
print(f"NOvA : {NOVA['n']} pts, E = {NOVA['E'].min():.0f}-{NOVA['E'].max():.0f} MeV")

# ═══════════════════════════════════════════════════════════════════════════
# 2. WAVE-PACKET MODEL (experiment-dependent L, matter, fixed params)
# ═══════════════════════════════════════════════════════════════════════════
def U_matrix(ex, t23):
    s12, s23, s13 = np.sin(ex['t12']), np.sin(t23), np.sin(ex['t13'])
    c12, c23, c13 = np.cos(ex['t12']), np.cos(t23), np.cos(ex['t13'])
    eid = np.exp(1j * ex['CP'])
    return np.array([
        [ c12*c13,                    s12*c13,                    s13/eid ],
        [-s12*c23 - c12*s23*s13*eid,  c12*c23 - s12*s23*s13*eid,  s23*c13 ],
        [ s12*s23 - c12*c23*s13*eid, -c12*s23 - s12*c23*s13*eid,  c23*c13 ]
    ], dtype=complex)

def P_uu_single(ex, E_MeV, sigma_x_m, U, delta13):
    E_eV = E_MeV * 1e6
    H = U @ np.diag([0.0, ex['d12']/(2*E_eV), delta13/(2*E_eV)]) @ U.conj().T
    H = H + np.diag([ex['V'], 0.0, 0.0])
    lam, W = np.linalg.eigh(H)
    L_iEV = ex['L_iEV']

    dl01, dl12, dl02 = lam[1]-lam[0], lam[2]-lam[1], lam[2]-lam[0]
    ph01, ph12, ph02 = dl01*L_iEV, dl12*L_iEV, dl02*L_iEV

    if sigma_x_m is None:                                   # sigma -> infinity
        d01 = d12 = d02 = 1.0
    else:
        sig_iEV = sigma_x_m * 1e-3 * km_to_iEV
        damp = lambda dl: np.exp(-(L_iEV / (2*np.sqrt(2)*E_eV*sig_iEV/dl))**2)
        d01, d12, d02 = damp(dl01), damp(dl12), damp(dl02)

    W1m = W[1,1].conj()*W[0,1]*W[1,0]*W[0,0].conj()
    W2m = W[1,2].conj()*W[0,2]*W[1,1]*W[0,1].conj()
    W3m = W[1,2].conj()*W[0,2]*W[1,0]*W[0,0].conj()
    W1t = W[1,1].conj()*W[2,1]*W[1,0]*W[2,0].conj()
    W2t = W[1,2].conj()*W[2,2]*W[1,1]*W[2,1].conj()
    W3t = W[1,2].conj()*W[2,2]*W[1,0]*W[2,0].conj()

    cm = sum((abs(W[0,k])**2)*(abs(W[1,k])**2) for k in range(3))
    ct = sum((abs(W[1,k])**2)*(abs(W[2,k])**2) for k in range(3))

    def tot(c, A, B, C):
        return (c + 2*(A.real*np.cos(ph01)*d01 + B.real*np.cos(ph12)*d12 + C.real*np.cos(ph02)*d02)
                  + 2*(A.imag*np.sin(ph01)*d01 + B.imag*np.sin(ph12)*d12 + C.imag*np.sin(ph02)*d02))

    P_ue = np.clip(tot(cm, W1m, W2m, W3m), 0, 1)
    P_ut = np.clip(tot(ct, W1t, W2t, W3t), 0, 1)
    return np.clip(1 - P_ue - P_ut, 0, 1)

def P_model(ex, s23, dm31, sigma_x_m, E_arr=None):
    E_use = ex['E'] if E_arr is None else E_arr
    U = U_matrix(ex, np.arcsin(np.sqrt(np.clip(s23, 0, 1))))
    return np.array([P_uu_single(ex, e, sigma_x_m, U, dm31) for e in E_use])

# ═══════════════════════════════════════════════════════════════════════════
# 3. CHI-SQUARE  (JUNO eq. 1 form, summed over experiments)
#
#  chi2_COMB(p) = chi2_MINOS(p) + chi2_NOvA(p)           (same structure as eq. 3.2
#                                                         of the JHEP reactor paper)
#  chi2_X = min_alpha { 2 sum_i [Nexp-Ndat+Ndat ln(Ndat/Nexp)] + (alpha/sig_alpha)^2 }
#  Nexp_i = (1+alpha_X) k_i Pmod_i(sin^2 th23, dm31, sigma_x ; L_X, rho_X)
#  sigma_x is common to both experiments.
# ═══════════════════════════════════════════════════════════════════════════
def chi2_exp(ex, s23, dm31, alpha, sigma_x_m):
    Pm = np.clip(P_model(ex, s23, dm31, sigma_x_m), 1e-6, None)
    Nexp = (1.0 + alpha) * ex['k'] * Pm
    poisson = 2.0 * np.sum(Nexp - ex['N'] + ex['N'] * np.log(ex['N'] / Nexp))
    return poisson + (alpha / SIG_ALPHA)**2

def chi2_pen(s23, dm31):
    if not USE_PENALTY:
        return 0.0
    return ((s23 - PEN_S23[0]) / PEN_S23[1])**2 + ((dm31 - PEN_DM31[0]) / PEN_DM31[1])**2

def split(theta, which):
    """-> {'M': (s23, dm31, alpha), 'N': (...)} depending on the fit type."""
    if which in ('M', 'N'):
        return {which: tuple(theta[:3])}
    if SHARED_OSC:
        s, d, aM, aN = theta
        return {'M': (s, d, aM), 'N': (s, d, aN)}
    return {'M': tuple(theta[:3]), 'N': tuple(theta[3:6])}

def chi2_obj(theta, sigma_x_m, which):
    tot = 0.0
    parts = split(theta, which)
    for key, (s23, dm31, a) in parts.items():
        if not (0.3 < s23 < 0.7 and 1e-3 < dm31 < 4e-3 and -0.5 < a < 0.5):
            return 1e10
        tot += chi2_exp(EXP[key], s23, dm31, a, sigma_x_m)
    if USE_PENALTY:
        if SHARED_OSC or which in ('M', 'N'):
            s23, dm31, _ = next(iter(parts.values()))
            tot += chi2_pen(s23, dm31)
        else:
            for (s23, dm31, _) in parts.values():
                tot += chi2_pen(s23, dm31)
    return tot

START = {'M': [0.55, 2.45e-3, 0.0],
         'N': [0.57, 2.41e-3 + 7.53e-5, 0.0]}
STEP  = {'M': [0.03, 0.1e-3, 0.03], 'N': [0.03, 0.1e-3, 0.03]}
if SHARED_OSC:
    START['C'] = [0.56, 2.45e-3, 0.0, 0.0]
    STEP['C']  = [0.03, 0.1e-3, 0.03, 0.03]
else:
    START['C'] = START['M'] + START['N']
    STEP['C']  = STEP['M'] + STEP['N']

def profile_chi2(sigma_x_m, which, start=None):
    start = np.array(START[which] if start is None else start, dtype=float)
    steps = np.array(STEP[which])
    simplex = np.vstack([start] + [start + steps[k]*np.eye(len(start))[k] for k in range(len(start))])
    res = minimize(chi2_obj, start, args=(sigma_x_m, which), method='Nelder-Mead',
                   options={'xatol': 1e-7, 'fatol': 1e-4, 'maxiter': 2500,
                            'initial_simplex': simplex})
    return res.fun, res.x

# ═══════════════════════════════════════════════════════════════════════════
# 4. SCANS: MINOS only, NOvA only, COMBINED  (sigma_x from chi2 only)
# ═══════════════════════════════════════════════════════════════════════════
sigma_grid = np.logspace(-18, -12, 50)                 # m

def scan(which):
    prof, pars = [], []
    x0 = START[which]
    for s in sigma_grid:
        c, x0 = profile_chi2(s, which, start=x0)       # warm start
        prof.append(c); pars.append(x0)
    prof, pars = np.array(prof), np.array(pars)
    c_pw, x_pw = profile_chi2(None, which)
    i_min = np.argmin(prof)
    c_min = min(prof[i_min], c_pw)
    sx_best = sigma_grid[i_min] if prof[i_min] <= c_pw else np.inf
    d = prof - c_min
    ok = d <= DCHI2_90
    return dict(prof=prof, pars=pars, c_pw=c_pw, x_pw=x_pw, i_min=i_min,
                c_min=c_min, sx_best=sx_best, d=d, d_pw=c_pw - c_min,
                lo=sigma_grid[ok].min() if ok.any() else np.nan,
                hi=sigma_grid[ok].max() if ok.any() else np.nan)

R = {w: scan(w) for w in ('M', 'N', 'C')}
LABEL = {'M': 'MINOS', 'N': 'NOvA', 'C': 'MINOS + NOvA'}

print(f"\nSHARED_OSC = {SHARED_OSC}, sigma_alpha = {SIG_ALPHA}, penalty = {USE_PENALTY}")
for w in ('M', 'N', 'C'):
    r = R[w]
    print(f"\n── {LABEL[w]} ──")
    print(f"chi2_min              = {r['c_min']:.3f}")
    print(f"best-fit sigma_x      = {r['sx_best']:.3e} m")
    print(f"best-fit params       = {r['pars'][r['i_min']]}")
    print(f"plane-wave chi2       = {r['c_pw']:.3f}  (Delta chi2 = {r['d_pw']:.3f}, "
          f"{'allowed' if r['d_pw'] <= DCHI2_90 else 'disfavoured'} at 90% CL)")
    print(f"plane-wave params     = {r['x_pw']}")
    if r['d_pw'] <= DCHI2_90:
        print(f"90% CL LOWER bound    : sigma_x > {r['lo']:.3e} m")
    else:
        print(f"90% CL window         : [{r['lo']:.3e}, {r['hi']:.3e}] m")

# per-experiment chi2 contributions at the combined best fit
rc = R['C']
th_c = rc['pars'][rc['i_min']] if np.isfinite(rc['sx_best']) else rc['x_pw']
sx_c = rc['sx_best'] if np.isfinite(rc['sx_best']) else None
print("\nChi2 contributions at the combined best fit:")
for key, (s23, dm31, a) in split(th_c, 'C').items():
    print(f"  {EXP[key]['name']:6s}: chi2 = {chi2_exp(EXP[key], s23, dm31, a, sx_c):.3f}  (N = {EXP[key]['n']})")

# ═══════════════════════════════════════════════════════════════════════════
# 5. PLOT: Delta chi2 profiles
# ═══════════════════════════════════════════════════════════════════════════
fig, ax = plt.subplots(figsize=(7.5, 5))
for w, col, ls in (('M', 'tab:green', '--'), ('N', 'tab:red', '-.'), ('C', 'blue', '-')):
    ax.plot(sigma_grid, R[w]['d'], color=col, ls=ls, lw=1.9, label=LABEL[w])
ax.axhline(DCHI2_90, color='k', ls=':', lw=1, label='90% CL')
ax.set_xscale('log')
ax.set_ylim(0, 10)
ax.set_xlabel(r'$\sigma_x$ (m)', fontsize=12)
ax.set_ylabel(r'$\Delta\chi^2$', fontsize=12)
ax.set_title(r'$\Delta\chi^2(\sigma_x)$ profiles: MINOS, NOvA and combined', fontsize=12)
ax.legend(fontsize=9)
plt.tight_layout()
plt.savefig("combined_dchi2_sigma_x_profile.png", dpi=200)
plt.show()

# ═══════════════════════════════════════════════════════════════════════════
# 6. PLOT: P_mumu data vs plane wave / wave packet at the COMBINED best fits
# ═══════════════════════════════════════════════════════════════════════════
pw_parts = split(R['C']['x_pw'], 'C')
wp_parts = split(th_c, 'C')

fig, axes = plt.subplots(2, 2, figsize=(13, 7), sharex='col',
                         gridspec_kw={'height_ratios': [3, 1], 'hspace': 0.05})
for j, key in enumerate(('M', 'N')):
    ex = EXP[key]
    E_fine = np.linspace(ex['E'].min(), ex['E'].max(), 400)
    s_pw, d_pw, a_pw = pw_parts[key]
    s_wp, d_wp, a_wp = wp_parts[key]
    Ppw_f = (1 + a_pw) * P_model(ex, s_pw, d_pw, None, E_fine)
    Ppw_d = (1 + a_pw) * P_model(ex, s_pw, d_pw, None)
    Pwp_f = (1 + a_wp) * P_model(ex, s_wp, d_wp, sx_c, E_fine)
    Pwp_d = (1 + a_wp) * P_model(ex, s_wp, d_wp, sx_c)
    lab = (rf'Wave packet ($\sigma_x={sx_c:.1e}$ m)' if sx_c is not None
           else 'Wave packet (best fit = plane wave)')

    a1, a2 = axes[0, j], axes[1, j]
    a1.errorbar(ex['E']/1000, ex['P'], yerr=[ex['el'], ex['eu']], fmt='o', ms=4, color='k',
                ecolor='gray', capsize=2, label=f"{ex['name']} data")
    a1.plot(E_fine/1000, Ppw_f, color='darkorange', lw=1.8, ls='-.', label='Plane wave (combined fit)')
    a1.plot(E_fine/1000, Pwp_f, color='blue', lw=1.8, label=lab + ' (combined fit)')
    a1.set_ylabel(r'$P(\nu_\mu\to\nu_\mu)$', fontsize=12)
    a1.set_ylim(0, 1.2)
    a1.set_title(rf"{ex['name']} ($L={ex['L']:.0f}$ km)", fontsize=12)
    a1.legend(fontsize=8, loc='lower right')

    a2.axhline(0, color='k', lw=0.8)
    a2.plot(ex['E']/1000, (ex['P'] - Ppw_d)/ex['sig'], 's', ms=4, color='darkorange', label='Plane wave')
    a2.plot(ex['E']/1000, (ex['P'] - Pwp_d)/ex['sig'], 'o', ms=4, color='blue', label='Wave packet')
    a2.set_xlabel(r'$E_\nu$ (GeV)', fontsize=12)
    a2.set_ylabel(r'(data$-$model)/$\sigma$', fontsize=11)
    a2.legend(fontsize=8, ncol=2)
plt.savefig("combined_Pmumu_wp_vs_pw.png", dpi=200, bbox_inches='tight')
plt.show()
