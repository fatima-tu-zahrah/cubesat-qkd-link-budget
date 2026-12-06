"""Choose the protocol settings that give the longest key for a given block.

With few detections, the best settings change: more pulses go into the
test basis and decoy states so that the estimates are tight enough.
"""
import numpy as np
from scipy.optimize import minimize

from .finite_key import ProtocolParams, SystemParams, expected_counts, key_length


def _to_params(x, mu3):
    mu1, mu2, p1, p2, px = x
    return ProtocolParams(mu1=mu1, mu2=mu2, mu3=mu3, p1=p1, p2=p2, p_x=px)


def optimize_protocol(eta, n_pulses, sys_: SystemParams = SystemParams(), mu3=2e-4):
    """Return (best key length, best ProtocolParams) for the given channel.

    A coarse grid search finds the region where a key exists (the key is
    exactly zero over large parts of parameter space, which stalls a local
    optimiser), then Nelder-Mead refines the best grid points.
    """
    def key_of(x):
        p = _to_params(x, mu3)
        if not p.valid() or p.mu1 > 1.0:
            return 0.0
        return key_length(expected_counts(eta, n_pulses, p, sys_), p, sys_)["key"]

    grid = []
    for mu1 in (0.3, 0.45, 0.6, 0.75, 0.9):
        for mu2 in (0.05, 0.1, 0.18, 0.28):
            for p1 in (0.2, 0.4, 0.6, 0.8):
                for p2 in (0.1, 0.25, 0.4):
                    for px in (0.5, 0.7, 0.85, 0.95):
                        x = (mu1, mu2, p1, p2, px)
                        grid.append((key_of(x), x))
    grid.sort(key=lambda g: -g[0])
    best_key, best_x = grid[0]
    if best_key <= 0:
        return 0.0, _to_params(best_x, mu3)

    for _, x0 in grid[:3]:
        res = minimize(lambda x: -key_of(x), x0, method="Nelder-Mead",
                       options=dict(xatol=1e-4, fatol=1e-3, maxiter=800))
        if -res.fun > best_key:
            best_key, best_x = -res.fun, tuple(res.x)
    return best_key, _to_params(best_x, mu3)
