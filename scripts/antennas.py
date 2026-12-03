#!/usr/bin/env python3

# Copyright 2026 by Thomas Telkamp
#
# SPDX-License-Identifier: MIT

import numpy as np

from astropy.coordinates import EarthLocation
import astropy.units as u

SPEED_OF_LIGHT = 299792458.0     # m/s
EARTH_ROTATION_RATE = 7.292115e-5  # rad/s, nominal (IERS)

ANTENNA_TABLE = {
    'dwingeloo': EarthLocation(lat=52.81213723180477, lon=6.396346463227839, height=70.26, ellipsoid="WGS84"),
    'stockert': EarthLocation(lat=50.56945422716262, lon=6.722011580738229, height=503.6, ellipsoid="WGS84"),
    'stockert_2m': EarthLocation(lat=50.5695061056416, lon=6.723182992220438, height=480, ellipsoid="WGS84"),
    'stockert_1m': EarthLocation(lat=50.56933956889883, lon=6.723980412727782, height=480, ellipsoid="WGS84"),
    'stockert_gps': EarthLocation(lat=50.5694894300997, lon=6.723360789125483, height=480, ellipsoid="WGS84"),
    'stockert_mb_gps': EarthLocation(lat=50.569497116740614, lon=6.723225334840987, height=480, ellipsoid="WGS84"),
    'bochum': EarthLocation(lat=51.426990, lon=7.192566, height=205, ellipsoid="WGS84"),
    'debilt': EarthLocation(lat=52.1018688270963, lon=5.17973411317635, height=51, ellipsoid="WGS84"),
    'debilt_gps': EarthLocation(lat=52.102008951201654, lon=5.1796902174021175, height=51, ellipsoid="WGS84"),
    'delft': EarthLocation(lat=51.999153, lon=4.373352, height=92, ellipsoid="WGS84"),  # estimation
    'ata_1a': EarthLocation.from_geocentric(-2524036.0307912203*u.m, -4123528.101172219*u.m, 4147706.408318585*u.m),
    'ata_4j': EarthLocation.from_geocentric(-2523898.1150373477*u.m, -4123456.314794732*u.m, 4147860.3045849088*u.m),
    # Positions below are for epoch 2026.5; plate motion moves them
    # about 2.5 cm/yr, so re-propagate them with the velocities given.
    # wsrt_rt2: antenna 7 from Charlot et al. 2002 (ITRF2000, epoch 1997.0, +-2 cm),
    #   moved 5 dish spacings (5 x 144 m) to RT2 using the 1997 relative array
    #   geometry, then propagated using etrs-itrs by converting
    #   ITRF2000(1997.0) -> ETRS2000 -> ITRF2020(2026.5)
    'wsrt_rt2': EarthLocation.from_geocentric(3828733.675*u.m,  442732.747*u.m, 5064921.869*u.m),
    # effelsberg: GSFC solution 2020c (sked position.cat, epoch 2021.0),
    #   propagated with the GSFC 2019d velocity v = (-14.31, 16.75, 10.77) mm/yr
    'effelsberg': EarthLocation.from_geocentric(4033947.1176*u.m, 486991.0113*u.m, 4900431.2157*u.m)
}

# Mount type and axis offset (m) per antenna, for the axis offset delay.
# The offset is the distance between the fixed and the moving axis; the
# extra path is -L*cos(el) for 'altaz' and -L*cos(dec) for 'equatorial'
# mounts, with L positive when the moving axis is displaced toward the source.
# Antennas not listed here have no known offset: see get_mount().
#
# Sources:
#   effelsberg: IVS antenna information file (A. Nothnagel), version 2025-10-26,
#               doi:10.48436/b00xg-3vg05, measured 1980: 0.0103 +- 0.0010 m
#   wsrt_rt2:   Charlot et al. 2002, "Improved Positions of Non-Geodetic EVN
#               Telescopes", 6th EVN Symposium, Table 4: 4.95 m a priori,
#               estimated correction 0.02 +- 0.02 m. Measured on antenna 7;
#               all WSRT dishes share the same mechanical design.
#   dwingeloo:  1.90 m, value provided by the project
#   stockert:   3.4 +- 0.2 m, measured on the 1958 cross-section drawing
#               (Mezger, Telefunken-Zeitung 122, Bild 7), scaled by the 25 m
#               reflector and checked against the 2.4 m main bearing
#   debilt:     0.187 m, value provided by the project
ANTENNA_MOUNT = {
    'dwingeloo': ('altaz', 1.90),
    'debilt': ('altaz', 0.187),
    'stockert': ('altaz', 3.4),
    'effelsberg': ('altaz', 0.0103),
    'wsrt_rt2': ('equatorial', 4.95),
}


def get_mount(name):
    """Return (mount type, axis offset in m) for an antenna, (None, 0.0) if unknown."""
    return ANTENNA_MOUNT.get(name, (None, 0.0))


def axis_offset_path(name, s_itrs):
    """Extra signal path (m) at an antenna from its axis offset.

    s_itrs is the direction from the antenna to the source in ITRS. The
    signal is received on the moving axis, which sits L from the fixed axis
    toward the source, so it arrives earlier than at the antenna position
    (the reference point on the fixed axis): the path is
    -L*sqrt(1 - (s.a)^2), with a the fixed axis, i.e. -L*cos(el) for an
    'altaz' and -L*cos(dec) for an 'equatorial' mount. 0 for antennas
    without a known offset.
    """
    mount, offset = get_mount(name)
    if offset == 0.0:
        return 0.0
    if mount == 'altaz':
        loc = ANTENNA_TABLE[name]
        lat, lon = loc.lat.rad, loc.lon.rad
        axis = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
    elif mount == 'equatorial':
        axis = np.array([0.0, 0.0, 1.0])
    else:
        raise ValueError(f"unknown mount type '{mount}' for antenna '{name}'")
    s = np.asarray(s_itrs, dtype=float)
    sa = np.dot(s, axis)/np.linalg.norm(s)
    return -offset*np.sqrt(max(0.0, 1.0 - sa*sa))


def rotation_velocity(name):
    """Velocity (m/s, ITRS axes) of an antenna from the Earth's rotation."""
    xyz = ANTENNA_TABLE[name].get_itrs().cartesian.xyz.to_value(u.m)
    return np.cross([0.0, 0.0, EARTH_ROTATION_RATE], xyz)


def print_mounts(*names):
    """Print the mount and axis offset used in the delay model per antenna."""
    for name in names:
        mount, offset = get_mount(name)
        if offset == 0.0:
            print(f"Axis offset {name}: none")
        else:
            print(f"Axis offset {name}: {mount}, {offset:.4f} m")
