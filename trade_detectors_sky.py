"""Trade study: detectors, sky conditions and ground telescope size.

Run:  python trade_detectors_sky.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cubelink import Payload, GroundStation, DETECTORS, SKY, background, pass_key

# daytime needs a much narrower field of view (adaptive optics) and filter
DAY_OPTICS = dict(fov=20e-6, filter_bw=0.1)


def main():
    os.makedirs("results", exist_ok=True)
    p = Payload()
    scenarios = list(SKY.items()) + [("Daytime + narrow FOV/filter", SKY["Clear daytime"])]

    print("Finite secure key per pass (kbit) and noise y0, baseline CubeSat")
    results = {}
    for dname, det in DETECTORS.items():
        for sname, rad in scenarios:
            extra = DAY_OPTICS if "narrow" in sname else {}
            g = GroundStation(detector=det, sky_radiance=rad, **extra)
            r = pass_key(p, g)
            results[(dname, sname)] = r["finite"] / 1e3
            print(f"  {dname:14s} | {sname:28s} | y0 = {background(p, g)['y0']:.1e} | "
                  f"{r['finite']/1e3:8.0f} kbit")

    fig, ax = plt.subplots(1, 2, figsize=(14, 4.8))
    x = np.arange(len(scenarios))
    width = 0.27
    colors = ["#1d4ed8", "#9ca3af", "#7c3aed"]
    for i, (dname, c) in enumerate(zip(DETECTORS, colors)):
        vals = [results[(dname, s)] for s, _ in scenarios]
        bars = ax[0].bar(x + (i - 1) * width, vals, width, color=c, label=dname)
        ax[0].bar_label(bars, labels=[f"{v:.0f}" if v > 0 else "0" for v in vals], fontsize=7)
    ax[0].set_xticks(x, [s for s, _ in scenarios], fontsize=8)
    ax[0].set(title="Detector choice vs sky brightness", ylabel="Finite key per pass (kbit)")
    ax[0].legend()

    apertures = np.array([0.25, 0.35, 0.5, 0.7, 1.0, 1.5])
    for (sname, rad), c in zip(list(SKY.items())[:2], ["#0d9488", "#c2410c"]):
        for dname, ls in [("Si SPAD", "-"), ("SNSPD", "--")]:
            k = [pass_key(p, GroundStation(aperture=a, sky_radiance=rad,
                                           detector=DETECTORS[dname]))["finite"] / 1e3 for a in apertures]
            ax[1].plot(apertures * 100, k, ls, color=c, marker="o", ms=4, label=f"{sname}, {dname}")
    ax[1].set(title="Ground telescope size", xlabel="Ground telescope diameter (cm)",
              ylabel="Finite key per pass (kbit)", yscale="log")
    ax[1].legend(fontsize=8)
    for a in ax:
        a.grid(alpha=0.3, which="both")
    fig.tight_layout()
    fig.savefig("results/detectors_sky.png", dpi=130)


if __name__ == "__main__":
    main()
