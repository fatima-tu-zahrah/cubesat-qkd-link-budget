"""Trade study: transmit telescope size vs pointing accuracy.

A bigger telescope makes a narrower beam, so more photons reach the ground,
but only while the beam is wider than the pointing error. Once jitter
dominates, the average footprint on the ground is set by the jitter, and
extra aperture stops helping (the gain saturates).

Run:  python trade_aperture_pointing.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

from cubelink import Payload, GroundStation, pass_key

APERTURES_CM = np.array([3, 4, 5, 6, 8, 10, 12, 15, 20])
JITTER_URAD = np.array([0.5, 1, 2, 3, 5, 7, 10, 15, 20])


def main():
    os.makedirs("results", exist_ok=True)
    g = GroundStation()
    key = np.zeros((len(JITTER_URAD), len(APERTURES_CM)))
    for i, j in enumerate(JITTER_URAD):
        for k, d in enumerate(APERTURES_CM):
            p = Payload(aperture=d / 100, pointing_jitter=j * 1e-6, pointing_bias=0.5 * j * 1e-6)
            key[i, k] = pass_key(p, g)["finite"] / 1e3

    print("Finite key per pass (kbit); rows = pointing jitter, columns = telescope diameter")
    print(f"{'jitter':>8}" + "".join(f"{d:>7.0f}cm" for d in APERTURES_CM) + "   best")
    for i, j in enumerate(JITTER_URAD):
        best = f"{APERTURES_CM[np.argmax(key[i])]} cm" if key[i].max() > 0 else "no key"
        print(f"{j:>6.1f}ur" + "".join(f"{v:9.0f}" for v in key[i]) + f"   {best}")

    fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
    masked = np.ma.masked_less_equal(key, 0)
    im = ax[0].pcolormesh(APERTURES_CM, JITTER_URAD, masked, shading="nearest",
                          norm=LogNorm(vmin=1, vmax=key.max()), cmap="viridis")
    ax[0].set(title="Finite secure key per pass (kbit)", xlabel="Transmit telescope diameter (cm)",
              ylabel="Pointing jitter, RMS (µrad)", yscale="log", xscale="log")
    ax[0].set_xticks(APERTURES_CM, [str(d) for d in APERTURES_CM])
    ax[0].set_yticks(JITTER_URAD, [f"{j:g}" for j in JITTER_URAD])
    # where the beam divergence equals twice the jitter: beyond this, pointing dominates
    d_cm = np.linspace(3, 20, 100)
    div_urad = 1.1 * 785e-9 / (np.pi * d_cm / 100 / 2 / 1.12) * 1e6
    ax[0].plot(d_cm, div_urad / 2, "--", color="#f472b6", lw=2, label="Beam divergence = 2 × jitter")
    ax[0].set_ylim(JITTER_URAD[0] * 0.8, JITTER_URAD[-1] * 1.2)
    ax[0].legend(loc="upper right", fontsize=8)
    fig.colorbar(im, ax=ax[0])

    for j, c in zip([1, 3, 10], ["#0d9488", "#1d4ed8", "#c2410c"]):
        i = list(JITTER_URAD).index(j)
        ax[1].plot(APERTURES_CM, key[i], "o-", color=c, label=f"{j} µrad jitter")
    ax[1].set(title="Bigger telescope only pays off with better pointing", xlabel="Transmit telescope diameter (cm)",
              ylabel="Finite key per pass (kbit)", yscale="symlog")
    ax[1].legend()
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("results/aperture_vs_pointing.png", dpi=130)


if __name__ == "__main__":
    main()
