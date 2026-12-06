"""Secure key from one overhead pass for a given payload and ground station."""
import numpy as np

from .budget import link_budget, background
from .orbit import overhead_pass
from .finite_key import SystemParams, asymptotic_key
from .optimize import optimize_protocol


def pass_key(payload, ground, altitude=500e3, min_elevation=20.0, e_misalign=0.01):
    """Finite-key and asymptotic secure key (bits) for one overhead pass."""
    t, rng, el = overhead_pass(altitude, min_elevation)
    dt = t[1] - t[0]
    _, eta = link_budget(payload, ground, rng, el)
    bg = background(payload, ground)
    sys_ = SystemParams(y0=bg["y0"], e_misalign=e_misalign)
    finite, prot = optimize_protocol(eta, payload.rep_rate * dt, sys_)
    asym = asymptotic_key(eta, payload.rep_rate * dt, sys_)
    return dict(finite=finite, asymptotic=asym, protocol=prot, y0=bg["y0"],
                duration=t[-1] - t[0], eta=eta, elevation=el)
