# Solar longitude of Mars from the sol number, shared by the extraction scripts.
import numpy as np


def sol_to_ls(sol):
    """ Solar longitude (deg) from the sol number (same algorithm as the LMD GCM, solar_longitude). """
    if sol > 669.:
        sol = sol - 669.
    year_day = 668.6          # sols per Martian year
    peri_day = 485.35         # date of perihelion (sols)
    e_elips = 0.09340         # orbital eccentricity
    timeperi = 1.90258341759902   # Ls of perihelion (rad)
    zz = (sol - peri_day) / year_day
    zanom = 2. * np.pi * (zz - int(zz))     # mean anomaly
    xref = abs(zanom)
    # Kepler equation zx0 - e sin(zx0) = xref solved by Newton iterations
    zx0 = xref + e_elips * np.sin(xref)
    for i in range(1, 20):
        zdx = -(zx0 - e_elips * np.sin(zx0) - xref) / (1. - e_elips * np.cos(zx0))
        zx0 = zx0 + zdx
    zx0 = zx0 + zdx
    if zanom < 0:
        zx0 = -zx0
    zteta = 2. * np.arctan(np.sqrt((1. + e_elips) / (1. - e_elips)) * np.tan(zx0 / 2.))   # true anomaly
    ls = zteta - timeperi
    if ls < 0.:
        ls = ls + 2. * np.pi
    if ls > 2. * np.pi:
        ls = ls - 2. * np.pi
    ls = ls * 180 / np.pi
    if sol > 668.6:
        ls = 359.94386443835532 + ((360 - 359.94386443835532) / 0.4) * (sol - 668.6)
    return ls
