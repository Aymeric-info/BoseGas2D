"""Independent re-derivation of the model and calibration numbers of docs/02, 03, 07 and of
model_note.pdf (couplings of its Fig. 1, beta, Galilean defect).
Run from anywhere: python3 docs/model_note/verify_model.py (about 5 s).

Written from scratch: scaling functions from the db3 filter, K and Gamma4 from refinement
equations, the projected two-body T-matrix by direct inversion at finite kappa with a
Lorentzian subtraction and an extrapolation kappa -> 0 (the package uses an exact IR
cancellation and the image of S instead). Units hbar = 2m = 1.
"""
import json
import numpy as np
from math import factorial
from scipy.integrate import quad
from scipy.optimize import brentq
import h5py
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
GAMMA = 0.5772156649015329

# ---------------------------------------------------------------- scaling functions (D6 = db3)
h = np.array([0.33267055295008261600, 0.80689150931109257649, 0.45987750211849157009,
              -0.13501102001025458870, -0.08544127388202666169, 0.03522629188570953660])
assert abs(h.sum() - np.sqrt(2)) < 1e-14

def kinetic_coeffs():
    # K_j = int s'(x) s'(x-j) dx = 4 sum_{k,l} h_k h_l K_{2j+l-k}, |j| <= 4, normalised by sum j^2 K_j = -2
    J = range(-4, 5)
    A = np.zeros((9, 9))
    for j in J:
        for k in range(6):
            for l in range(6):
                i = 2 * j + l - k
                if -4 <= i <= 4:
                    A[j + 4, i + 4] += 4 * h[k] * h[l]
    w, V = np.linalg.eig(A)
    # eigenvalue 1 of the map K -> 4 A2 K
    idx = np.argmin(abs(w - 1))
    K = np.real(V[:, idx])
    K = K / (-0.5 * sum(j**2 * K[j + 4] for j in J))
    return K, w[idx]

def gamma4():
    # G(a,b,d) = int s s_a s_b s_d = 2 sum h_k h_l h_m h_n G(2a+l-k, 2b+m-k, 2d+n-k), sum G = 1
    rng = range(-4, 5)
    idx = {}
    for a in rng:
        for b in rng:
            for d in rng:
                if max(0, a, b, d) - min(0, a, b, d) <= 4:
                    idx[(a, b, d)] = len(idx)
    n = len(idx)
    A = np.zeros((n, n))
    for (a, b, d), row in idx.items():
        for k in range(6):
            for l in range(6):
                for m in range(6):
                    for nn in range(6):
                        key = (2 * a + l - k, 2 * b + m - k, 2 * d + nn - k)
                        if key in idx:
                            A[row, idx[key]] += 2 * h[k] * h[l] * h[m] * h[nn]
    w, V = np.linalg.eig(A)
    i = np.argmin(abs(w - 1))
    g = np.real(V[:, i])
    g /= g.sum()
    G = np.zeros((9, 9, 9))
    for (a, b, d), row in idx.items():
        G[a + 4, b + 4, d + 4] = g[row]
    return G, w[i], sorted(abs(w))[-3:]

K, lamK = kinetic_coeffs()
K6 = np.array([295 / 56, -356 / 105, 92 / 105, -4 / 35, -3 / 560])
print("K from refinement:", K[4:], " eigenvalue", lamK)
print("  max |K - wMPS.K6| =", abs(K[4:] - K6).max(), " sum K =", K.sum())

G4, lamG, top = gamma4()
G4file = np.real(h5py.File(f"{ROOT}/wMPS/data/gamma4_D6_save_arr.h5", "r")["Γ4arr"][()])
d1 = abs(G4 - G4file).max()
d2 = abs(G4[::-1, ::-1, ::-1] - G4file).max()
print("Gamma4_000 =", G4[4, 4, 4], " nonzero:", (abs(G4) > 1e-14).sum(), " eigenvalue", lamG)
print("  max |Gamma4 - file| =", d1, "(reflected:", d2, ")")
# file may be stored in another index order: compare sorted values too
print("  sorted-values diff:", abs(np.sort(G4.ravel()) - np.sort(G4file.ravel())).max())

def eps(q):
    return K6[0] + 2 * sum(K6[s] * np.cos(s * q) for s in range(1, 5))

TAY = [2 * sum(K6[s] * (-1) ** n * s ** (2 * n) for s in range(1, 5)) / factorial(2 * n) for n in range(0, 12)]
print("Taylor of eps: q^0..q^4 coefficients:", TAY[0], TAY[1], TAY[2], " q^6:", TAY[3])

def eps_minus_q2(q):
    if abs(q) > 0.3:
        return eps(q) - q * q
    return sum(TAY[n] * q ** (2 * n) for n in range(3, 12))

# ---------------------------------------------------------------- contact matrix S
S = np.zeros((9, 9))
for a in range(-4, 5):
    for b in range(-4, 5):
        for m in range(-4, 5):
            if -4 <= m + b <= 4:
                S[a + 4, b + 4] += G4[a + 4, m + 4, m + b + 4]
ev = np.sort(np.linalg.eigvalsh(S))[::-1]
print("S eigenvalues:", ev[:5], " 1^T S - e0^T:", abs(S.sum(0) - np.eye(9)[4]).max())

# ---------------------------------------------------------------- beta_6
I, _ = quad(lambda q: eps_minus_q2(q) / (q * q * eps(q)) if q > 0 else 0.0, 0, np.pi, epsabs=1e-14, epsrel=1e-13, limit=200)
beta6 = 1 / np.pi**2 + I / np.pi
print("beta6 =", beta6)

# ---------------------------------------------------------------- projected two-body T-matrix
def channel_g(j, kappa, m2):
    """int_{-pi}^{pi} dq/2pi cos(qj)/(kappa^2 + m2 + eps(q)), lattice units."""
    if m2 > 0:
        f = lambda q: np.cos(q * j) / (kappa**2 + m2 + eps(q))
        v, _ = quad(f, 0, np.pi, epsabs=1e-14, epsrel=1e-13, limit=400, points=[min(1.0, np.sqrt(m2 + kappa**2))])
        return v / np.pi
    # k = 0: subtract the Lorentzian 1/(kappa^2 + q^2) and add it back analytically
    f = lambda q: -np.cos(q * j) * eps_minus_q2(q) / ((kappa**2 + eps(q)) * (kappa**2 + q * q))
    v, _ = quad(f, 0, np.pi, epsabs=1e-15, epsrel=1e-13, limit=400, points=[kappa, 10 * kappa])
    if j == 0:
        tail, _ = quad(lambda q: 1 / (kappa**2 + q * q), np.pi, np.inf, epsabs=1e-15)
    else:
        tail, _ = quad(lambda q: 1 / (kappa**2 + q * q), np.pi, np.inf, weight="cos", wvar=abs(j))
    lor = np.exp(-kappa * abs(j)) / (2 * kappa) - tail / np.pi
    return v / np.pi + lor

def Ghat(kappa, L, M):
    """Sum over channels |k| <= M of the pair propagator at E = -2 kappa^2, matrix in offsets."""
    gj = np.zeros(9)
    for k in range(-M, M + 1):
        m2 = (2 * np.pi * k / L) ** 2
        for j in range(9):
            gj[j] += -0.5 * channel_g(j, kappa, m2)
    return np.array([[gj[abs(a - b)] for b in range(9)] for a in range(9)])

def inv_T_minus_ir(c, kappa, L, M, cache={}):
    key = (kappa, L, M)
    if key not in cache:
        cache[key] = Ghat(kappa, L, M)
    G = cache[key]
    W = (2 * c / L) * S
    one = np.ones(9)
    T = one @ W @ np.linalg.solve(np.eye(9) - G @ W, one)
    return 1 / T - 1 / (4 * kappa)

KAPPAS = np.array([1e-3, 2e-3, 4e-3, 8e-3])

def c1d_lattice(c, L, M):
    """1/(2 c_1D) = lim_{kappa->0} [1/T - 1/(4 kappa)], polynomial extrapolation in kappa."""
    F = [inv_T_minus_ir(c, k, L, M) for k in KAPPAS]
    p = np.polyfit(KAPPAS, F, 3)
    return 1 / (2 * p[-1])

def c1d_phys(c, Ly, M, r):
    dx = 2.0 ** -r
    return c1d_lattice(c, Ly / dx, M) / dx

def target_c1d(a, Ly):
    return 2 * np.pi / (Ly * np.log(Ly / (2 * np.pi * a)))

def solve_c(f):
    """root in u = 1/c of f(u) = c1d(1/u) - target on the physical branch: scan u downward from
    large u (weak coupling, f < 0) to the first sign change (before the pole)."""
    us = np.geomspace(5.0, 1e-3, 60)
    prev = us[0]
    fp = f(prev)
    assert fp < 0
    for u in us[1:]:
        fu = f(u)
        if fu > 0:
            return 1 / brentq(f, u, prev, xtol=1e-13)
        prev, fp = u, fu
    raise ValueError("no root")

def calibrate_R1p(a, Ly, M, r):
    t = target_c1d(a, Ly)
    return solve_c(lambda u: c1d_phys(1 / u, Ly, M, r) - t)

def harmonic(M):
    return sum(1 / j for j in range(1, M + 1))

def calibrate_R1(a, Ly, M):
    return 2 * np.pi / (np.log(Ly / (2 * np.pi * a)) - harmonic(M))

# Result 2 / 1D: c0(r) that simulates c = 8 (M = 0, Ly = 1)
c0 = [solve_c(lambda u, r=r: c1d_phys(1 / u, 1.0, 0, r) - 8.0) for r in range(2, 6)]
print("c0(r) for c = 8, r = 2..5:", np.round(c0, 4))

# first-order check of Result 2: 1/(c_1D Ly) - 1/c - H_M/2pi ~ -beta (2M+1) dx/Ly at small c and dx
for (Ly, M, r) in [(4.0, 1, 6), (4.0, 2, 6)]:
    c = 1e-3
    lhs = 1 / (c1d_phys(c, Ly, M, r) * Ly) - 1 / c - harmonic(M) / (2 * np.pi)
    dx = 2.0 ** -r
    # continuum remainder of the closed channels at finite dx is O(dx^2); report the ratio
    print(f"Result 2 at Ly={Ly}, M={M}, r={r}: slope/(-(2M+1)dx/Ly) =", lhs / (-(2 * M + 1) * dx / Ly), " beta6 =", beta6)

# R1' couplings of the sizing table (docs/07 'Measured'): 2.445, 2.752, 2.596, 2.512, 2.469, 2.273
a = 0.0173
rows = [(2, 1, 1), (2, 1, 2), (4, 2, 2), (8, 4, 2), (16, 8, 2), (16, 8, 1)]
cs = []
for Ly, M, r in rows:
    c = calibrate_R1p(a, Ly, M, r)
    cs.append(c)
    print(f"Ly={Ly:2d} M={M} dx=1/{2**r}:  R1' c = {c:.4f}   R1 c_M = {calibrate_R1(a, Ly, M):.4f}")

# couplings of the two-boson ED (runs/coupling/twobody.json)
tb = json.load(open(f"{ROOT}/runs/coupling/twobody.json"))["two_particles"]
worst = 0
for e in tb:
    if e["recipe"] == "R1p" and e.get("wavelet", "D6") == "D6":
        c = calibrate_R1p(a, e["Ly"], e["M"], e["r"])
        worst = max(worst, abs(c / e["c"] - 1))
print("two-boson R1' couplings: max relative difference with the package:", worst)

# ---------------------------------------------------------------- continuum cylinder (Result 1)
# (1/Ly) sum_{|k|<=M} 1/(4 sqrt(kap^2+ky^2)) - int_{|ky|<Lam} dky/2pi 1/(4 sqrt(kap^2+ky^2)), Lam = 2pi(M+1/2)/Ly
for Ly in (2.0, 8.0):
    for kap in (1e-3, 1e-4):
        Mbig = 200000
        ks = np.arange(1, Mbig + 1)
        ky = 2 * np.pi * ks / Ly
        ssum = 1 / (4 * kap * Ly) + 2 * np.sum(1 / (4 * np.sqrt(kap**2 + ky**2))) / Ly
        Lam = 2 * np.pi * (Mbig + 0.5) / Ly
        integ = np.arcsinh(Lam / kap) / (4 * np.pi)
        # plane: 1/T = (1/8pi) ln(4 e^{-2g}/(kap^2 a^2)); cylinder: + (sum - integral)
        aa = 0.0173
        invT = np.log(4 * np.exp(-2 * GAMMA) / (kap**2 * aa**2)) / (8 * np.pi) + ssum - integ
        c1d = 1 / (2 * Ly * (invT - 1 / (4 * kap * Ly)))
        print(f"Result 1, Ly={Ly}, kappa={kap}: c_1D numeric = {c1d:.8f}, formula = {target_c1d(aa, Ly):.8f}")

# ---------------------------------------------------------------- disc cutoff and poles
print("pole of the disc: Lambda a =", 2 * np.exp(-GAMMA), "; cylinder Lambda_y a =", np.exp(-GAMMA),
      "; M_max/(Ly/a) =", np.exp(-GAMMA) / (2 * np.pi))

# ---------------------------------------------------------------- Bogoliubov drift at fixed c
def efl(Lam, mu=1.0):
    f = lambda u: np.sqrt(u * (u + 2 * mu)) - u - mu
    v, _ = quad(f, 0, Lam**2, limit=400)
    return v / (8 * np.pi)
for Lam in (10.0, 40.0):
    print(f"e_fl(Lam={Lam}) = {efl(Lam):.6f}, closed form {-(1/(16*np.pi))*(np.log(2*Lam**2) - 0.5):.6f}, "
          f"drift per doubling {efl(2*Lam)-efl(Lam):.6f} vs -ln2/8pi = {-np.log(2)/(8*np.pi):.6f}")

# ---------------------------------------------------------------- Mora-Castin targets
def mc(mu, a, I=1.0005):
    e = 1 / np.log(8 / (mu * a * a * np.exp(2 * GAMMA + 1)))
    om = -(mu**2 / (16 * np.pi)) * (1 / e + 0.5 + (8 * I / np.pi) * e)
    n = (mu / (8 * np.pi)) * (1 / e + (8 * I / np.pi) * e + (4 * I / np.pi) * e**2)
    return om, n, e
for na2 in (1e-6, 1e-5, 1e-4, 1e-3):
    aa = brentq(lambda x: mc(1.0, x)[1] * x * x - na2, 1e-6, 0.5)
    om, n, e = mc(1.0, aa)
    print(f"na2={na2:g}: a = {aa:.5f}, Omega/A = {om:.4f}, n = {n:.4f}, eps_mu = {e:.4f}")
om, n, _ = mc(1.0, 0.0173)
print("a = 0.0173: Omega/A =", om, " n =", n, " na2 =", n * 0.0173**2,
      " drift/|Omega| per doubling =", np.log(2) / (8 * np.pi) / abs(om))

# ---------------------------------------------------------------- Galilean defect (section 6)
# pair of total transverse momentum Q with the single coupling c_M(a): even Q sees H_{M-|Q|/2}; odd Q has
# half-integer relative momenta, threshold channels +-1/2, closed channels [j(j+1)]^{-1/2}
jj = np.arange(1, 2_000_001, dtype=float)
C = np.sum(1 / np.sqrt(jj * (jj + 1)) - 1 / jj) - 1 / (2 * 2_000_000)
def ln_aQ(M, Q):
    Q = abs(Q)
    if Q % 2 == 0:
        return harmonic(M) - harmonic(M - Q // 2)
    return harmonic(M) - sum(1 / np.sqrt(j * (j + 1)) for j in range(1, M - (Q + 1) // 2 + 1)) + C
print("C =", C, "; a_Q/a at M = 2: Q=1", np.exp(ln_aQ(2, 1)), " Q=2", np.exp(ln_aQ(2, 2)))
