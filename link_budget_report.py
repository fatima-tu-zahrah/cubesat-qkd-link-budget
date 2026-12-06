"""Print and plot the full link budget for the baseline CubeSat payload.

Run:  python link_budget_report.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from cubelink import (Payload, GroundStation, link_budget, background, slant_range,
                      to_db, pass_key, SKY, DETECTORS)

ALT = 500e3
ELEVATIONS = (90, 60, 40, 20)


def main():
    os.makedirs("results", exist_ok=True)
    p, g = Payload(), GroundStation()

    print("BASELINE CUBESAT QKD DOWNLINK")
    print(f"  Payload : {p.aperture*100:.0f} cm telescope, {p.wavelength*1e9:.0f} nm, M2 = {p.m2}, "
          f"divergence {p.divergence*1e6:.1f} urad, pointing {p.pointing_bias*1e6:.0f} urad bias + "
          f"{p.pointing_jitter*1e6:.0f} urad jitter, {p.rep_rate/1e6:.0f} MHz")
    print(f"  Ground  : {g.aperture*100:.0f} cm telescope, {g.fov*1e6:.0f} urad FOV, {g.filter_bw:.0f} nm filter, "
          f"{g.detector.name} detectors")
    print()
    header = f"{'Loss item (dB)':24s}" + "".join(f"{e:>8d} deg" for e in ELEVATIONS)
    print(header)
    print("-" * len(header))
    rows = {}
    for e in ELEVATIONS:
        items, total = link_budget(p, g, slant_range(ALT, e), e)
        for k, v in items.items():
            rows.setdefault(k, []).append(to_db(v))
        rows.setdefault("TOTAL", []).append(to_db(total))
    rows["Slant range (km)"] = [slant_range(ALT, e) / 1e3 for e in ELEVATIONS]
    for k, vals in rows.items():
        if k == "TOTAL":
            print("-" * len(header))
        print(f"{k:24s}" + "".join(f"{v:12.1f}" for v in vals))

    bg = background(p, g)
    print(f"\nBackground ({[k for k, v in SKY.items() if v == g.sky_radiance][0]}): "
          f"sky {bg['sky_cps']:.0f} cps + dark {bg['dark_cps']:.0f} cps in a "
          f"{bg['window']*1e9:.2f} ns window -> y0 = {bg['y0']:.1e} per pulse")
    r = pass_key(p, g)
    print(f"One overhead pass ({r['duration']:.0f} s above 20 deg): finite key {r['finite']/1e3:.0f} kbit, "
          f"asymptotic {r['asymptotic']/1e3:.0f} kbit")

    # waterfall chart at 40 degrees
    items, total = link_budget(p, g, slant_range(ALT, 40), 40)
    names = list(items) + ["Total"]
    losses = [to_db(v) for v in items.values()]
    starts = np.concatenate([[0], np.cumsum(losses)[:-1]])
    fig, ax = plt.subplots(figsize=(9, 4.5))
    colors = ["#7c3aed"] * len(losses)
    ax.barh(names[:-1], losses, left=starts, color=colors)
    ax.barh(["Total"], [to_db(total)], color="#c2410c")
    for i, (s0, l) in enumerate(zip(starts, losses)):
        ax.text(s0 + l + 0.3, i, f"{l:.1f} dB", va="center", fontsize=8)
    ax.text(to_db(total) + 0.3, len(losses), f"{to_db(total):.1f} dB", va="center", fontsize=9, weight="bold")
    ax.invert_yaxis()
    ax.set(title="CubeSat QKD downlink budget at 40° elevation (500 km orbit)", xlabel="Cumulative loss (dB)",
           xlim=(0, to_db(total) + 6))
    ax.grid(alpha=0.3, axis="x")
    fig.tight_layout()
    fig.savefig("results/link_budget.png", dpi=130)


if __name__ == "__main__":
    main()
