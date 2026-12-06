"""Link budget for a satellite-to-ground QKD downlink.

Every loss is tracked as its own line item, like an engineering link budget:

    transmitter optics -> beam truncation -> free-space spreading -> pointing
    -> atmosphere -> receiver optics -> detector

plus the background noise collected by the ground telescope.
"""
from dataclasses import dataclass, field
import numpy as np

H_PLANCK = 6.62607015e-34
C_LIGHT = 299792458.0
R_EARTH = 6371e3


@dataclass
class Payload:
    """Quantum transmitter on the satellite."""
    aperture: float = 0.08          # m, transmit telescope diameter
    wavelength: float = 785e-9      # m
    m2: float = 1.1                 # beam quality factor (1 = perfect Gaussian)
    optics_eff: float = 0.80        # transmission of the payload optics
    pointing_bias: float = 1.0e-6   # rad, static pointing offset
    pointing_jitter: float = 2.0e-6 # rad RMS per axis
    rep_rate: float = 100e6         # pulses per second

    @property
    def waist(self):
        # aperture radius / 1.12: the truncation that maximises far-field intensity
        return self.aperture / 2 / 1.12

    @property
    def divergence(self):
        """Far-field half-angle divergence (1/e^2 intensity), rad."""
        return self.m2 * self.wavelength / (np.pi * self.waist)


@dataclass
class Detector:
    name: str
    efficiency: float
    dark_counts: float      # per detector, counts per second
    jitter: float           # s, timing jitter (FWHM)
    n_detectors: int = 4    # passive-basis BB84 receiver

    @property
    def window(self):
        """Coincidence window around the expected arrival time."""
        return max(3 * self.jitter, 0.1e-9)


DETECTORS = {
    "Si SPAD": Detector("Si SPAD", 0.55, 100.0, 350e-12),
    "Low-cost SPAD": Detector("Low-cost SPAD", 0.45, 500.0, 600e-12),
    "SNSPD": Detector("SNSPD", 0.85, 10.0, 50e-12),
}

# sky spectral radiance in W m^-2 sr^-1 nm^-1 (Moon / Sun outside the field of view)
SKY = {"Moonless night": 1e-8, "Full-moon night": 1e-6, "Clear daytime": 1e-3}


@dataclass
class GroundStation:
    aperture: float = 0.50          # m, receive telescope diameter
    optics_eff: float = 0.50        # telescope + filters + coupling
    fov: float = 100e-6             # rad, full-angle field of view
    filter_bw: float = 1.0          # nm, spectral filter bandwidth
    zenith_transmission: float = 0.80
    detector: Detector = field(default_factory=lambda: DETECTORS["Si SPAD"])
    sky_radiance: float = SKY["Full-moon night"]


def slant_range(altitude, elevation_deg):
    el = np.radians(elevation_deg)
    r = R_EARTH + altitude
    return np.sqrt(r**2 - (R_EARTH * np.cos(el)) ** 2) - R_EARTH * np.sin(el)


def link_budget(p: Payload, g: GroundStation, distance, elevation_deg):
    """Return the line-item efficiencies (linear) and the total transmittance."""
    w0 = p.waist
    a_tx = p.aperture / 2
    a_rx = g.aperture / 2
    trunc = 1 - np.exp(-2 * a_tx**2 / w0**2)

    w = np.sqrt(w0**2 + (p.divergence * distance) ** 2)      # beam radius at the ground
    geo_ideal = 1 - np.exp(-2 * a_rx**2 / w**2)               # perfect pointing

    # pointing: Gaussian jitter (per axis) + static bias, averaged over time.
    # The telescope is much smaller than the beam footprint, so the collected
    # power follows the time-averaged intensity at the beam offset:
    #   <I>/I0 = W^2/(W^2 + 4 s^2) * exp(-2 b^2 / (W^2 + 4 s^2))
    w2 = w**2 + 4 * (p.pointing_jitter * distance) ** 2
    bias = p.pointing_bias * distance
    pointing = w**2 / w2 * np.exp(-2 * bias**2 / w2)

    atm = g.zenith_transmission ** (1 / np.sin(np.radians(elevation_deg)))
    items = {
        "Transmitter optics": p.optics_eff,
        "Beam truncation": trunc,
        "Free-space spreading": geo_ideal,
        "Pointing error": pointing,
        "Atmosphere": atm,
        "Receiver optics": g.optics_eff,
        "Detector efficiency": g.detector.efficiency,
    }
    total = 1.0
    for v in items.values():
        total = total * v
    return items, total


def background(p: Payload, g: GroundStation):
    """Noise clicks per pulse window (y0) and the background count rate."""
    omega = np.pi * (g.fov / 2) ** 2
    area = np.pi * (g.aperture / 2) ** 2
    power = g.sky_radiance * omega * area * g.filter_bw
    photon_rate = power / (H_PLANCK * C_LIGHT / p.wavelength)
    sky_counts = photon_rate * g.optics_eff * g.detector.efficiency
    dark = g.detector.dark_counts * g.detector.n_detectors
    rate = sky_counts + dark
    return dict(sky_cps=sky_counts, dark_cps=dark, total_cps=rate,
                y0=rate * g.detector.window, window=g.detector.window)


def to_db(x):
    return -10 * np.log10(x)
