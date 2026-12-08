"""Read the EHT April 11, 2017 circular-feed UVFITS products."""

import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

from polarization import STATIONS


# Elevation coefficient of the field rotation for each station mount.
# A constant feed angle offset is degenerate with the complex station leakage.
ELEVATION_SIGN = {"AP": 1, "AZ": 1, "LM": -1, "PV": -1, "SM": -1, "SR": -1}


def _feed_rotation(xyz, station, greenwich_ha, dec):
    x, y, z = xyz[station].T
    latitude = np.arctan2(z, np.hypot(x, y))
    hour_angle = greenwich_ha + np.arctan2(y, x)
    cos_ha = np.cos(hour_angle)
    sin_elev = np.sin(latitude) * np.sin(dec) + np.cos(latitude) * np.cos(dec) * cos_ha
    elevation = np.arcsin(np.clip(sin_elev, -1, 1))
    parallactic = np.arctan2(np.sin(hour_angle), np.tan(latitude) * np.cos(dec) - np.sin(dec) * cos_ha)
    signs = np.array([ELEVATION_SIGN.get(name, 0) for name in STATIONS])
    return np.exp(2j * (parallactic + signs[station] * elevation))


def _read_band(path, band):
    with fits.open(path, memmap=False) as hdus:
        header, groups = hdus[0].header, hdus[0].data
        if header["MJD"] != 57854 or header["DATE-OBS"][:10] != "2017-04-11":
            raise ValueError(f"{path} is outside the April 11, 2017 observation.")
        stokes_codes = header["CRVAL3"] + (np.arange(1, header["NAXIS3"] + 1) - header["CRPIX3"]) * header["CDELT3"]
        if not np.array_equal(stokes_codes, [-1, -2, -3, -4]):
            raise ValueError(f"{path} must contain circular correlations in RR, LL, RL, LR order.")

        antennas = hdus["AIPS AN"].data
        stations = {int(row["NOSTA"]): STATIONS.index(row["ANNAME"])
                    for row in antennas if row["ANNAME"] in STATIONS}
        xyz = np.zeros((len(STATIONS), 3))
        for row in antennas:
            station = stations.get(int(row["NOSTA"]))
            if station is not None:
                xyz[station] = row["STABXYZ"]

        baseline = groups.par("BASELINE").astype(int)
        a = np.array([stations.get(i, -1) for i in baseline // 256])
        b = np.array([stations.get(i, -1) for i in baseline % 256])
        ghz = header["CRVAL4"] / 1e9
        u, v = (groups.par(key).astype(float) * ghz for key in ("UU---SIN", "VV---SIN"))
        raw = groups.data[:, 0, 0, 0, 0, :, :].astype(float)
        weight = raw[..., 2]
        keep = (a >= 0) & (b >= 0) & (a != b) & (np.hypot(u, v) > 0.6)
        keep &= np.all(weight[:, :2] > 0, axis=1)
        a, b, u, v, weight = (array[keep] for array in (a, b, u, v, weight))
        visibility = raw[keep, :, 0] + 1j * raw[keep, :, 1]
        jd = groups.par("DATE")[keep]
        utc_s = np.rint((jd - (2400000.5 + header["MJD"])) * 86400).astype(int)
        epochs, inverse = np.unique(jd, return_inverse=True)
        with iers.conf.set_temp("auto_download", False):
            gmst = Time(epochs, format="jd", scale="utc").sidereal_time("mean", "greenwich").rad
        greenwich_ha = gmst[inverse] - np.deg2rad(header["OBSRA"])
        dec = np.deg2rad(header["OBSDEC"])

    # Reversal sends (u,v) to (-u,-v) and takes the conjugate transpose
    # of the two-by-two visibility matrix, interchanging RL and LR.
    swap = a > b
    a[swap], b[swap] = b[swap].copy(), a[swap].copy()
    u[swap] *= -1
    v[swap] *= -1
    hand_order = [0, 1, 3, 2]
    visibility[swap] = visibility[swap][:, hand_order].conj()
    weight[swap] = weight[swap][:, hand_order]
    return {
        "day": np.full(len(a), 11), "band": np.full(len(a), band), "utc_s": utc_s,
        "a": a, "b": b, "u_gl": u, "v_gl": v, "visibility": visibility, "weight": weight,
        "feed_a": _feed_rotation(xyz, a, greenwich_ha, dec),
        "feed_b": _feed_rotation(xyz, b, greenwich_ha, dec),
    }


def load_observations(hi_path, lo_path):
    """Combine the two bands from one calibration in canonical station order.

    Baselines are in gigalambda. Rows include the complex visibilities in Jy
    and their input inverse variances in RR, LL, RL, LR order.
    """
    hi, lo = _read_band(hi_path, 0), _read_band(lo_path, 1)
    return {key: np.concatenate((hi[key], lo[key])) for key in hi}
