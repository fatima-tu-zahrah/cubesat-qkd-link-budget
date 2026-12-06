"""Geometry of a satellite pass over a ground station.

Simplified model: circular orbit, the satellite passes directly overhead
(zenith pass), Earth is a sphere and does not rotate during the pass.
"""
import numpy as np

R_EARTH = 6371e3          # m
GM = 3.986004418e14       # m^3/s^2


def orbital_period(altitude_m):
    r = R_EARTH + altitude_m
    return 2 * np.pi * np.sqrt(r**3 / GM)


def overhead_pass(altitude_m=500e3, min_elevation_deg=10.0, dt=1.0):
    """Return time, slant range and elevation for one overhead pass.

    Only the part of the pass above `min_elevation_deg` is returned.
    t = 0 is the moment the satellite is at zenith.
    """
    r = R_EARTH + altitude_m
    omega = np.sqrt(GM / r**3)                 # angular speed, rad/s

    # central angle where the satellite drops below the elevation mask
    el_min = np.radians(min_elevation_deg)
    theta_max = np.arccos(R_EARTH * np.cos(el_min) / r) - el_min
    t_max = theta_max / omega

    t = np.arange(-t_max, t_max + dt, dt)
    theta = omega * t                          # Earth-central angle
    rng = np.sqrt(R_EARTH**2 + r**2 - 2 * R_EARTH * r * np.cos(theta))
    sin_el = (r * np.cos(theta) - R_EARTH) / rng
    elevation = np.degrees(np.arcsin(np.clip(sin_el, -1, 1)))
    return t, rng, elevation
