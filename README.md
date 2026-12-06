# CubeSat QKD Payload Link Budget Tool

A design tool for **sizing a small-satellite quantum key distribution (QKD) transmitter** and its ground station. It builds a line-by-line optical link budget, works out the background noise from the night (or day) sky, and turns everything into the **secure key per pass** with a full finite-key security analysis.

Use it to answer payload-design questions such as:

- How big should the transmit telescope be?
- How accurately must the satellite point?
- Which detectors should the ground station use?
- Can it work under a full moon, or in daylight?

## Baseline design

| | |
|---|---|
| Orbit | 500 km, overhead pass, data used above 20° elevation (296 s) |
| Payload | 8 cm telescope, 785 nm, M² = 1.1, 100 MHz decoy-state BB84 source |
| Pointing | 1 µrad bias + 2 µrad RMS jitter |
| Ground station | 50 cm telescope, 100 µrad field of view, 1 nm filter, 4 Si SPAD detectors |
| Sky | Full-moon night |

## Link budget

![Link budget](results/link_budget.png)

| Loss item (dB) | 90° | 60° | 40° | 20° |
|---|---|---|---|---|
| Transmitter optics | 1.0 | 1.0 | 1.0 | 1.0 |
| Beam truncation | 0.4 | 0.4 | 0.4 | 0.4 |
| Free-space spreading | 20.8 | 21.9 | 24.2 | 28.3 |
| Pointing error | 1.2 | 1.2 | 1.2 | 1.2 |
| Atmosphere | 1.0 | 1.1 | 1.5 | 2.8 |
| Receiver optics | 3.0 | 3.0 | 3.0 | 3.0 |
| Detector efficiency | 2.6 | 2.6 | 2.6 | 2.6 |
| **Total** | **29.8** | **31.1** | **33.8** | **39.2** |

**Background noise:** about 1,700 sky photons/s plus 400 dark counts/s, in a 1.05 ns window, giving y₀ = 2.2×10⁻⁶ noise clicks per pulse.

**Secure key from one pass:** 854 kbit (finite key), against 3.5 Mbit asymptotic.

## Trade studies

### Telescope size vs pointing accuracy

![Aperture vs pointing](results/aperture_vs_pointing.png)

- A bigger transmit telescope narrows the beam and puts more photons on the ground, **as long as pointing keeps up**
- Once the pointing jitter is larger than about half the beam divergence (pink line), the footprint on the ground is set by the jitter and **extra aperture stops helping**. With 0.5 µrad jitter, going from 8 to 20 cm gives ~9× more key; with 5 µrad jitter, less than 2×.
- With **10 µrad jitter or worse, no key** is possible from this ground station, whatever the telescope size. Fine pointing is the real driver for a CubeSat QKD payload.

### Detectors, sky brightness and ground telescope

![Detectors and sky](results/detectors_sky.png)

| Finite key per pass (kbit) | Moonless night | Full-moon night | Clear daytime | Daytime, 20 µrad FOV + 0.1 nm filter |
|---|---|---|---|---|
| Si SPAD | 1043 | 854 | 0 | 488 |
| Low-cost SPAD | 521 | 370 | 0 | 74 |
| SNSPD | 1856 | 1806 | 0 | 1662 |

- **Superconducting nanowire detectors (SNSPDs)** roughly double the key: they have higher efficiency, almost no dark counts, and their low timing jitter allows a 7× narrower time window that lets in less sky light
- **Daylight** gives no key with standard optics. Narrowing the field of view and the spectral filter brings it back, but that needs good seeing or tip-tilt correction.
- A **larger ground telescope** helps strongly, since the satellite's beam footprint is several metres wide

## The model

**Transmitter.** Gaussian beam with waist w₀ = (D/2)/1.12, the truncation that maximises far-field intensity, and divergence θ = M²λ/(πw₀).

**Free-space spreading.** Beam radius at the ground W = √(w₀² + (θL)²); collected fraction 1 − exp(−2a²/W²) for a telescope of radius a.

**Pointing.** Static bias b and Gaussian jitter σ per axis reduce the time-averaged intensity at the station by W²/(W² + 4σ²L²) · exp(−2b²L²/(W² + 4σ²L²)).

**Atmosphere.** Clear-sky transmission T<sub>zenith</sub><sup>1/sin(elevation)</sup>.

**Background.** P<sub>b</sub> = H<sub>sky</sub> · Ω<sub>FOV</sub> · πa² · Δλ, converted to photon counts and multiplied by receiver and detector efficiency. Sky radiance values (Moon and Sun outside the field of view): moonless night 10⁻⁸, full-moon night 10⁻⁶ and clear daytime 10⁻³ W m⁻² sr⁻¹ nm⁻¹. The coincidence window is 3× the detector timing jitter.

**Secure key.** The pass is pooled into one block and the **finite-key decoy-state BB84 bounds of Lim et al. (2014)** are applied, with all protocol settings optimised (shared with the [finite-key project](https://github.com/fatima-tu-zahrah/finite-key-satellite-qkd)).

## Run it

```bash
pip install -r requirements.txt
python link_budget_report.py       # full budget table + waterfall chart
python trade_aperture_pointing.py  # telescope size vs pointing
python trade_detectors_sky.py      # detectors, sky and ground telescope
```

Change the design in `cubelink/budget.py`: `Payload`, `GroundStation`, `DETECTORS` and `SKY`.

## Project structure

```
cubelink/
  budget.py       payload, ground station, detectors, link budget, background noise
  analysis.py     secure key from one pass
  finite_key.py   Lim et al. finite-key bounds
  optimize.py     protocol-parameter optimisation
  orbit.py        overhead pass geometry
link_budget_report.py, trade_aperture_pointing.py, trade_detectors_sky.py
```

## Limitations

- Overhead pass, clear sky; turbulence fading is not included (it is small for downlinks with a large ground telescope, see the [free-space optical channel project](https://github.com/fatima-tu-zahrah/free-space-optical-channel))
- Pointing loss uses the time-averaged intensity; short fades from jitter are not modelled separately
- No detector dead time or saturation (count rates here are low)
- Detector numbers are representative, not a specific product's datasheet

## References

- W. T. Buttler, R. J. Hughes et al., *Practical free-space quantum key distribution over 1 km*, Phys. Rev. Lett. 81, 3283 (1998)
- C. Bonato, A. Tomaello, V. Da Deppo, G. Naletto and P. Villoresi, *Feasibility of satellite quantum key distribution*, New J. Phys. 11, 045017 (2009)
- C. C. W. Lim et al., *Concise security bounds for practical decoy-state quantum key distribution*, Phys. Rev. A 89, 022307 (2014)
- S.-K. Liao et al., *Satellite-to-ground quantum key distribution*, Nature 549, 43–47 (2017)

## Author

Fatima Tu Zahra, Electrical Engineering undergrad
