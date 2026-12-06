"""Finite-key security analysis of decoy-state BB84.

Implements the bounds of C. C. W. Lim, M. Curty, N. Walenta, F. Xu and
H. Zbinden, "Concise security bounds for practical decoy-state quantum key
distribution", Phys. Rev. A 89, 022307 (2014).

Protocol: Alice sends weak laser pulses with one of three intensities
mu1 > mu2 + mu3, mu2 > mu3 >= 0, chosen with probabilities p1, p2, p3.
Both parties pick the X basis with probability pX (key) and Z with 1 - pX (test).
With a finite number of detections, every quantity Alice and Bob estimate has
statistical uncertainty, bounded here with Hoeffding's inequality. The key
must be shortened to stay secure even in the worst case those bounds allow.
"""
from dataclasses import dataclass, field
import numpy as np

LN2 = np.log(2)


@dataclass
class ProtocolParams:
    mu1: float = 0.6
    mu2: float = 0.15
    mu3: float = 2e-4
    p1: float = 0.7          # probability of signal intensity mu1
    p2: float = 0.2          # probability of decoy mu2; p3 = 1 - p1 - p2
    p_x: float = 0.8         # probability of choosing the X (key) basis

    @property
    def p3(self):
        return 1 - self.p1 - self.p2

    def valid(self):
        return (self.mu1 > self.mu2 + self.mu3 and self.mu2 > self.mu3 >= 0
                and 0 < self.p1 < 1 and 0 < self.p2 < 1 and self.p3 > 0 and 0 < self.p_x < 1)


@dataclass
class SystemParams:
    y0: float = 1e-6            # background + dark count probability per pulse
    e_misalign: float = 0.01    # optical misalignment error
    f_ec: float = 1.16          # error-correction inefficiency
    eps_sec: float = 1e-10      # secrecy parameter
    eps_cor: float = 1e-15      # correctness parameter


def h2(x):
    x = np.clip(x, 1e-15, 1 - 1e-15)
    return -x * np.log2(x) - (1 - x) * np.log2(1 - x)


def expected_counts(eta, n_pulses, prot: ProtocolParams, sys_: SystemParams):
    """Expected sifted detections n and errors m per basis and intensity.

    eta and n_pulses may be arrays (e.g. time steps of a satellite pass);
    counts are summed over them.
    """
    eta, n_pulses = np.atleast_1d(eta), np.atleast_1d(n_pulses)
    out = {}
    for basis, pb in (("X", prot.p_x), ("Z", 1 - prot.p_x)):
        for k, (mu, pk) in enumerate(((prot.mu1, prot.p1), (prot.mu2, prot.p2), (prot.mu3, prot.p3))):
            detect = 1 - (1 - sys_.y0) * np.exp(-eta * mu)
            error = sys_.e_misalign * (1 - np.exp(-eta * mu)) + 0.5 * sys_.y0
            out[("n", basis, k)] = float(np.sum(n_pulses * pb**2 * pk * detect))
            out[("m", basis, k)] = float(np.sum(n_pulses * pb**2 * pk * error))
    return out


def _gamma(a, b, c, d):
    if b <= 0 or b >= 0.5 or c <= 0 or d <= 0:
        return np.inf
    arg = (c + d) / (c * d * (1 - b) * b) * (21 ** 2) / a**2
    return np.sqrt((c + d) * (1 - b) * b / (c * d * LN2) * np.log2(arg))


def _single_photon_bounds(n, basis, mus, ps, eps):
    """Lower bounds on vacuum (s0) and single-photon (s1) detections in a basis."""
    mu1, mu2, mu3 = mus
    tau0 = sum(p * np.exp(-m) for m, p in zip(mus, ps))
    tau1 = sum(p * np.exp(-m) * m for m, p in zip(mus, ps))
    n_tot = sum(n[("n", basis, k)] for k in range(3))
    delta = np.sqrt(n_tot / 2 * np.log(21 / eps))
    lo = [np.exp(m) / p * (n[("n", basis, k)] - delta) for k, (m, p) in enumerate(zip(mus, ps))]
    hi = [np.exp(m) / p * (n[("n", basis, k)] + delta) for k, (m, p) in enumerate(zip(mus, ps))]

    s0 = max(tau0 * (mu2 * lo[2] - mu3 * hi[1]) / (mu2 - mu3), 0.0)
    s1 = tau1 * mu1 * (lo[1] - hi[2] - (mu2**2 - mu3**2) / mu1**2 * (hi[0] - s0 / tau0))
    s1 /= mu1 * (mu2 - mu3) - mu2**2 + mu3**2
    return s0, max(s1, 0.0), tau1, n_tot


def key_length(n, prot: ProtocolParams, sys_: SystemParams):
    """Secure key length (bits) from expected counts `n` (see expected_counts).

    Returns a dict with the key length and the intermediate estimates.
    """
    mus = (prot.mu1, prot.mu2, prot.mu3)
    ps = (prot.p1, prot.p2, prot.p3)
    eps = sys_.eps_sec

    s_x0, s_x1, _, n_x = _single_photon_bounds(n, "X", mus, ps, eps)
    _, s_z1, tau1, _ = _single_photon_bounds(n, "Z", mus, ps, eps)

    m_z = sum(n[("m", "Z", k)] for k in range(3))
    dm = np.sqrt(m_z / 2 * np.log(21 / eps))
    m_hi_2 = np.exp(prot.mu2) / prot.p2 * (n[("m", "Z", 1)] + dm)
    m_lo_3 = np.exp(prot.mu3) / prot.p3 * (n[("m", "Z", 2)] - dm)
    v_z1 = tau1 * (m_hi_2 - m_lo_3) / (prot.mu2 - prot.mu3)

    if s_z1 <= 0 or s_x1 <= 0:
        phi_x = 0.5
    else:
        ratio = v_z1 / s_z1
        phi_x = min(ratio + _gamma(eps, ratio, s_z1, s_x1), 0.5)

    m_x = sum(n[("m", "X", k)] for k in range(3))
    e_x = m_x / n_x if n_x > 0 else 0.5
    leak_ec = sys_.f_ec * n_x * h2(e_x)

    ell = (s_x0 + s_x1 * (1 - h2(phi_x)) - leak_ec
           - 6 * np.log2(21 / eps) - np.log2(2 / sys_.eps_cor))
    return dict(key=max(np.floor(ell), 0.0), n_x=n_x, qber=e_x, s_x1=s_x1, phi_x=phi_x)


def asymptotic_key(eta, n_pulses, sys_: SystemParams):
    """Ideal reference: infinitely many decoys and pulses (GLLP / Lo-Ma-Chen).

    Uses efficient BB84 (almost all pulses in the key basis, no sifting loss)
    and the best signal intensity, so it is the true upper limit that the
    finite-key result approaches as the block grows.
    """
    eta, n_pulses = np.atleast_1d(eta), np.atleast_1d(n_pulses)
    best = 0.0
    for mu in np.linspace(0.1, 1.0, 91):
        q = sys_.y0 + 1 - np.exp(-eta * mu)
        eq = 0.5 * sys_.y0 + sys_.e_misalign * (1 - np.exp(-eta * mu))
        y1 = sys_.y0 + eta
        q1 = y1 * mu * np.exp(-mu)
        e1q1 = (0.5 * sys_.y0 + sys_.e_misalign * eta) * mu * np.exp(-mu)
        Q, EQ, Q1, E1Q1 = (np.sum(n_pulses * x) for x in (q, eq, q1, e1q1))
        best = max(best, Q1 * (1 - h2(E1Q1 / Q1)) - sys_.f_ec * Q * h2(EQ / Q))
    return best
