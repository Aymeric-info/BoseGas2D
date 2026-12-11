"""Exact Gaussian solution of the quadratic toy model in the mixed basis (reference for the notebook).

Model (H_code = 2^r H, D6 scaling functions in x, plane waves |k| <= M in y, k_y = 2 pi k / L_y):

  H_code = sum_{n,k} [ 2^{3r} sum_s K_s a+_{n,k} a_{n+s,k} + 2^r (k_y^2 + mu) a+_{n,k} a_{n,k} ]
         + 2^r lam sum_n sum_{|k|<=M} (a_{n,k} a_{n,-k} + h.c.)

Chain: one site per mode (n, k), cell = one slice, order (0, +1, -1, +2, -2, ...).

This file shares no code with the Julia package wMixedBasisMPS: energies and correlators come from
theta integrals of the Bogoliubov dispersion, entanglement from a real-space (Williamson)
diagonalisation of an open chain. The two routes were checked against each other to 4e-12
(energies) and 1.5e-10 (entropies) before being used here.
"""
import math
import numpy as np
from scipy import integrate, special
from numpy.polynomial import chebyshev as Ch, polynomial as Po

K6 = np.array([295 / 56, -356 / 105, 92 / 105, -4 / 35, -3 / 560])  # wMPS.K6
CHEB = np.array([K6[0], 2 * K6[1], 2 * K6[2], 2 * K6[3], 2 * K6[4]])  # eps in cos(s theta) = T_s(z)

################################################################################
# Model basics
################################################################################
def eps(th):
    return K6[0] + 2 * sum(K6[s] * np.cos(s * th) for s in range(1, 5))


def kvals(M):
    return [0] + [s * k for k in range(1, M + 1) for s in (1, -1)]


def slot(k):
    return 0 if k == 0 else (2 * k - 1 if k > 0 else -2 * k)


def ky(k, Ly):
    return 2 * math.pi * k / Ly


class P:
    def __init__(s, mu, lam, r, M, Ly):
        assert mu > 2 * abs(lam), "unstable: need mu > 2|lam|"
        s.mu, s.lam, s.r, s.M, s.Ly = float(mu), float(lam), int(r), int(M), float(Ly)
        s.W = 2 * M + 1
        s.dx = 2.0 ** -r

    def A(s, th, k):  # A_k(theta) without the global 2^r
        return 4.0 ** s.r * eps(th) + ky(k, s.Ly) ** 2 + s.mu

    def E(s, th, k):
        A = s.A(th, k)
        return np.sqrt((A - 2 * s.lam) * (A + 2 * s.lam))

    def EmA(s, th, k):  # E - A, cancellation-free
        A = s.A(th, k)
        return -4 * s.lam ** 2 / (A + s.E(th, k))

    def tag(s):
        return dict(mu=s.mu, lam=s.lam, r=s.r, M=s.M, Ly=s.Ly)


################################################################################
# Route Q: theta quadrature
################################################################################
def _edges(r):
    # geometric partition of [0, pi]: the integrand varies on theta ~ 2^-r * sqrt(mu)
    return np.concatenate([[0.0], math.pi * 2.0 ** -np.arange(r + 10, -1, -1.0)])


def theta_avg(f, r, method="quad"):
    """(1/2pi) int_{-pi}^{pi} f(theta) dtheta for even f."""
    ed = _edges(r)
    tot = 0.0
    if method == "quad":
        for a, b in zip(ed[:-1], ed[1:]):
            tot += integrate.quad(f, a, b, epsabs=1e-17, epsrel=1e-13, limit=200)[0]
    else:  # Gauss-Legendre, 80 nodes per panel
        x, w = np.polynomial.legendre.leggauss(80)
        for a, b in zip(ed[:-1], ed[1:]):
            t = 0.5 * (b - a) * x + 0.5 * (b + a)
            tot += 0.5 * (b - a) * np.sum(w * f(t))
    return tot / math.pi


def energy_per_slice(mu, lam, r, M, Ly, method="quad"):
    """Ground-state energy per slice of H_code: e = 2^r * 1/2 sum_k <E_k - A_k>_theta."""
    p = P(mu, lam, r, M, Ly)
    return 2.0 ** r * 0.5 * sum(theta_avg(lambda t: p.EmA(t, k), r, method) for k in kvals(M))


def mode_occupation(p, k):
    """<a+_{n,k} a_{n,k}> = <(A/E - 1)/2>_theta."""
    return theta_avg(lambda t: 2 * p.lam ** 2 / (p.E(t, k) * (p.A(t, k) + p.E(t, k))), p.r)


def pair_amplitude(p, k):
    """<a_{n,k} a_{n,-k}> = -<lam/E>_theta."""
    return -theta_avg(lambda t: p.lam / p.E(t, k), p.r)


def inf_correlators(p, k, dmax, nth=2 ** 16):
    """N_k(d) = <a+_{n,k} a_{n+d,k}>, P_k(d) = <a_{n,k} a_{n+d,-k}>, d = 0..dmax (trapezoid = exact
    up to e^{-kappa nth} since the integrand is analytic in the strip |Im theta| < kappa)."""
    th = 2 * math.pi * np.arange(nth) / nth
    A, E = p.A(th, k), p.E(th, k)
    fN = 2 * p.lam ** 2 / (E * (A + E))
    fP = -p.lam / E
    N = np.real(np.fft.fft(fN))[: dmax + 1] / nth
    Pp = np.real(np.fft.fft(fP))[: dmax + 1] / nth
    return N, Pp


def kappa(p, k=None):
    """Decay rate (per slice) of all correlators: distance to the real axis of the nearest branch
    point of E_k(theta), i.e. 4^r eps(theta) = -(mu + k_y^2 -+ 2|lam|) continued to complex theta."""
    ks = kvals(p.M) if k is None else [k]
    best = np.inf
    for kk in ks:
        for sgn in (+1, -1):
            target = -(p.mu + ky(kk, p.Ly) ** 2 - sgn * 2 * abs(p.lam)) / 4.0 ** p.r
            c = Ch.cheb2poly(CHEB)
            c[0] -= target
            for z in Po.polyroots(c):
                best = min(best, abs(np.imag(np.arccos(complex(z)))))
    return best


################################################################################
# Route BF: real-space quadratic Hamiltonians and Williamson diagonalisation
################################################################################
def build_hg(p, modes, Nx, periodic):
    """h, g of H = sum h_ij a+_i a_j + 1/2 sum g_ij (a_i a_j + h.c.), modes = list of (n, k)."""
    if periodic:
        assert Nx >= 9
    idx = {m: i for i, m in enumerate(modes)}
    n_ = len(modes)
    h = np.zeros((n_, n_))
    g = np.zeros((n_, n_))
    c3, c1 = 2.0 ** (3 * p.r), 2.0 ** p.r
    for (n, k), i in idx.items():
        h[i, i] += c3 * K6[0] + c1 * (ky(k, p.Ly) ** 2 + p.mu)
        for s in range(1, 5):
            m = n + s
            if periodic:
                m %= Nx
            j = idx.get((m, k))
            if j is not None:
                h[i, j] += c3 * K6[s]
                h[j, i] += c3 * K6[s]
        j = idx.get((n, -k))
        if j is not None:
            g[i, j] += 2 * c1 * p.lam  # sum_k a_k a_{-k} counts each k != 0 pair twice
    return h, g


def williamson_gs(h, g):
    """Ground state of 1/2 x X x + 1/2 p Pm p - 1/2 tr h (X = h+g, Pm = h-g):
    energy, V_xx, V_pp (symmetrised covariances, vacuum = 1/2), normal-mode frequencies."""
    X, Pm = h + g, h - g
    wX, UX = np.linalg.eigh(X)
    assert wX.min() > 0
    Xh = (UX * np.sqrt(wX)) @ UX.T
    Xmh = (UX / np.sqrt(wX)) @ UX.T
    Q = Xh @ Pm @ Xh
    w2, U = np.linalg.eigh((Q + Q.T) / 2)
    assert w2.min() > 0
    om = np.sqrt(w2)
    Qh = (U * om) @ U.T
    Qmh = (U / om) @ U.T
    Vxx = 0.5 * Xmh @ Qh @ Xmh
    Vpp = 0.5 * Xh @ Qmh @ Xh
    E0 = 0.5 * om.sum() - 0.5 * np.trace(h)
    return E0, Vxx, Vpp, om


def sector_modes(k, Nx):
    return [(n, k) for n in range(Nx)] + ([(n, -k) for n in range(Nx)] if k > 0 else [])


################################################################################
# Gaussian entanglement tools
################################################################################
def s_of_nu(nu):
    nu = np.asarray(nu)
    a, b = nu + 0.5, np.clip(nu - 0.5, 1e-300, None)
    return float(np.sum(a * np.log(a) - np.where(nu - 0.5 > 1e-15, b * np.log(b), 0.0)))


def symplectic_nu(Vxx, Vpp):
    L = np.linalg.cholesky(Vxx)
    w = np.linalg.eigvalsh(L.T @ Vpp @ L)
    return np.sqrt(np.clip(w, 0.25, None))


def charged_modes(Nm, Pm, plus, minus, k):
    """Entanglement modes (occupation n_i, K_y charge q_i) of a sector block.
    Nm, Pm: <a+_i a_j>, <a_i a_j> on the block's modes; plus/minus: indices of +k / -k modes."""
    if k == 0:
        nu = symplectic_nu(Nm + 0.5 * np.eye(len(Nm)) + Pm, Nm + 0.5 * np.eye(len(Nm)) - Pm)
        return [(v - 0.5, 0) for v in nu]
    G11 = np.eye(len(plus)) + Nm[np.ix_(plus, plus)]
    G12 = Pm[np.ix_(plus, minus)]
    G22 = Nm[np.ix_(minus, minus)]
    etaG = np.block([[G11, G12], [-G12.T, -G22]])
    lamb = np.sort(np.linalg.eigvals(etaG).real)
    out = []
    for l in lamb:
        if l >= 0.5:
            out.append((l - 1.0, +k))  # positive norm: b quanta carry +k
        else:
            out.append((-l, -k))
    return out


def block_cov_from_inf(Nd, Pd, k, Ap, Am):
    """Covariances of sector k restricted to +k sites Ap and -k sites Am (infinite chain)."""
    sites = [(n, +1) for n in Ap] + ([(n, -1) for n in Am] if k > 0 else [])
    m = len(sites)
    Nm = np.zeros((m, m))
    Pm = np.zeros((m, m))
    for i, (n, si) in enumerate(sites):
        for j, (l, sj) in enumerate(sites):
            d = abs(n - l)
            if si == sj:
                Nm[i, j] = Nd[d]
                if k == 0:
                    Pm[i, j] = Pd[d]
            elif k > 0:
                Pm[i, j] = Pd[d]
    plus = [i for i, s in enumerate(sites) if s[1] == 1]
    minus = [i for i, s in enumerate(sites) if s[1] == -1]
    return Nm, Pm, plus, minus


def sector_entropy_routeA(p, k, split, L):
    """S of one cut for sector k from a block of L slices whose two ends are the same cut type.
    split=False: slice cut; split=True: the cut between +k and -k sites of a slice."""
    Nd, Pd = inf_correlators(p, k, L + 2)
    Ap = list(range(L))
    Am = list(range(-1, L - 1)) if split else list(range(L))
    Nm, Pm, plus, minus = block_cov_from_inf(Nd, Pd, k, Ap, Am)
    nu = symplectic_nu(Nm + 0.5 * np.eye(len(Nm)) + Pm, Nm + 0.5 * np.eye(len(Nm)) - Pm)
    return 0.5 * s_of_nu(nu)


def sector_modes_routeB(p, k, inA_plus, inA_minus, L):
    """Open chain of 2L slices (sector k only, exact block of H), cut at slice L:
    A = slices < L, plus the slot of slice L given by inA_plus / inA_minus."""
    Nx = 2 * L
    modes = sector_modes(k, Nx)
    _, Vxx, Vpp, _ = williamson_gs(*build_hg(p, modes, Nx, False))
    Nm = 0.5 * (Vxx + Vpp) - 0.5 * np.eye(len(modes))
    Pm = 0.5 * (Vxx - Vpp)
    A = [i for i, (n, kk) in enumerate(modes)
         if n < L or (n == L and ((kk >= 0 and inA_plus) or (kk < 0 and inA_minus)))]
    if k == 0:
        A = [i for i, (n, kk) in enumerate(modes) if n < L or (n == L and inA_plus)]
    NA, PA = Nm[np.ix_(A, A)], Pm[np.ix_(A, A)]
    sub = [modes[i] for i in A]
    plus = [i for i, (n, kk) in enumerate(sub) if kk >= 0]
    minus = [i for i, (n, kk) in enumerate(sub) if kk < 0]
    return charged_modes(NA, PA, plus, minus, k)


def charge_distribution(modes, Kmax=64):
    """P(K_A) of a Gaussian cut from G(z) = prod (1-x)/(1 - x z^q), evaluated by FFT."""
    nz = 4 * Kmax
    z = np.exp(2j * math.pi * np.arange(nz) / nz)
    G = np.ones(nz, dtype=complex)
    for n, q in modes:
        x = n / (n + 1)
        G *= (1 - x) / (1 - x * z ** q)
    c = np.real(np.fft.fft(G)) / nz  # coefficient of z^K sits at index K mod nz
    PK = {K: c[K % nz] for K in range(-Kmax, Kmax + 1)}
    K2 = sum(q * q * n * (n + 1) for n, q in modes)
    return PK, K2


################################################################################
# Single-site reduced state
################################################################################
def fock_distribution(N, Pa, mmax=200):
    """Occupation distribution of a zero-mean single-mode Gaussian state with <a+a> = N, <aa> = Pa:
    G(z) = sum p_m z^m = [(Vxx+1/2 - z(Vxx-1/2)) (Vpp+1/2 - z(Vpp-1/2))]^{-1/2}."""
    Vx, Vp = N + 0.5 + Pa, N + 0.5 - Pa
    w1, w2 = (Vx - 0.5) / (Vx + 0.5), (Vp - 0.5) / (Vp + 0.5)
    c = math.sqrt((Vx + 0.5) * (Vp + 0.5))
    beta = np.ones(mmax + 1)
    for j in range(1, mmax + 1):
        beta[j] = beta[j - 1] * (2 * j - 1) / (2 * j)
    a = beta * w1 ** np.arange(mmax + 1)
    b = beta * w2 ** np.arange(mmax + 1)
    return np.convolve(a, b)[: mmax + 1] / c


################################################################################
# Continuum limits
################################################################################
def F_closed(a2, b2):
    """int_0^inf [sqrt((q^2+a^2)(q^2+b^2)) - q^2 - (a^2+b^2)/2] dq
       = -(b/3) [(a^2+b^2) E(m) - 2 a^2 K(m)],  m = 1 - a^2/b^2."""
    b = math.sqrt(b2)
    if a2 == 0:
        return -b ** 3 / 3
    m = 1 - a2 / b2
    return -(b / 3) * ((a2 + b2) * special.ellipe(m) - 2 * a2 * special.ellipk(m))


def e_continuum_x(mu, lam, M, Ly):
    """r -> infinity limit of e (energy per unit length): sum_k F(a_k^2, b_k^2) / (2 pi)."""
    return sum(F_closed(mu + ky(k, Ly) ** 2 - 2 * abs(lam), mu + ky(k, Ly) ** 2 + 2 * abs(lam))
               for k in kvals(M)) / (2 * math.pi)


def beta6():
    """beta = (1/2pi) [2/pi - int_{-pi}^{pi} (1/eps - 1/theta^2) dtheta]; eps = theta^2 gives 1/pi^2."""
    # near 0, 1/eps - 1/t^2 ~ -0.146 t^2: the piece [0, 1e-3] is ~1e-10, below the quoted digits
    I = 2 * integrate.quad(lambda t: 1 / eps(t) - 1 / t ** 2, 1e-3, math.pi, epsrel=1e-13, limit=200)[0]
    return (2 / math.pi - I) / (2 * math.pi)


def e2d_circular(mu, lam, Lam):
    """Energy per area -(1/2) int_{|q|<Lam} d^2q/(2pi)^2 (A - E), A = q^2 + mu, B = 2 lam, closed form."""
    B = 2 * abs(lam)
    def prim(v):
        s = math.sqrt(v * v - B * B)
        return v * v / 2 - 0.5 * (v * s - B * B * math.log(v + s))
    return -(prim(Lam ** 2 + mu) - prim(mu)) / (8 * math.pi)


################################################################################
# Per-bond quantities of the chain
################################################################################
def cut_modes(p, k, split):
    """Entanglement modes (occupation, K_y charge) of the sector {k, -k} across a cut of the chain:
    between two slices (split=False) or between the sites +k and -k of a slice (split=True)."""
    L = int(max(30, math.ceil(20 / kappa(p, k))))
    return sector_modes_routeB(p, k, True, not split, L) if split else \
        sector_modes_routeB(p, k, False, False, L)


def entropy_of_modes(modes):
    return s_of_nu([n + 0.5 for n, _ in modes])


def bond_modes(p, order=None):
    """Entanglement modes of every bond of the unit cell. The ground state is a product over the
    sectors {0}, {+1, -1}, ..., so a bond only needs to know which pairs it splits. `order` is the
    list of transverse modes along the cell (default (0, +1, -1, ...)); bond j is to the right of
    site j, the last one being the cut between two slices."""
    order = kvals(p.M) if order is None else list(order)
    cache = {}
    def get(k, split):
        if (k, split) not in cache:
            cache[(k, split)] = cut_modes(p, k, split)
        return cache[(k, split)]
    out = []
    for j in range(len(order)):
        left = set(order[: j + 1])
        ms = list(get(0, False))
        for k in range(1, p.M + 1):
            ms += get(k, (k in left) != (-k in left))
        out.append(ms)
    return out


def bond_entropies(p, order=None):
    return [entropy_of_modes(ms) for ms in bond_modes(p, order)]


def schmidt_spectrum(modes, wmin=1e-14):
    """Schmidt weights (squared Schmidt values) above `wmin` and their K_y charges, sorted. The
    spectrum of a Gaussian cut is a product of geometric distributions (1 - x) x^m, x = n/(n+1)."""
    md = sorted([(n / (n + 1), q) for n, q in modes if n > 1e-18], key=lambda t: -t[0])
    lx = [math.log(x) for x, _ in md]
    l0 = sum(math.log1p(-x) for x, _ in md)
    T = math.log(wmin)
    probs, charges = [], []
    stack = [(0, l0, 0)]
    while stack:
        i, lp, Q = stack.pop()
        probs.append(lp)
        charges.append(Q)
        for j in range(i, len(md)):
            if lp + lx[j] < T:
                break
            lpm, Qm = lp, Q
            while lpm + lx[j] >= T:
                lpm += lx[j]
                Qm += md[j][1]
                stack.append((j + 1, lpm, Qm))
    w = np.exp(np.array(probs))
    order = np.argsort(-w)
    return w[order], np.array(charges)[order]


def chi_for_weight(modes, tol):
    """Number of Schmidt values to keep for a discarded weight below `tol`."""
    w, _ = schmidt_spectrum(modes, wmin=tol * 1e-4)
    return int(np.searchsorted(np.cumsum(w), 1 - tol) + 1)

