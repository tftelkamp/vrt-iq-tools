#!/usr/bin/env python3

# Copyright 2026 by Thomas Telkamp
#
# SPDX-License-Identifier: MIT

from astropy.coordinates import EarthLocation
import astropy.units as u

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
    # Positions below are for epoch 2026.92 (2026-12-02); plate motion moves them
    # about 2.5 cm/yr, so re-propagate them with the velocities given.
    # wsrt_rt2: antenna 7 from Charlot et al. 2002 (ITRF2000, epoch 1997.0, +-2 cm),
    #   moved 5 dish spacings (5 x 144 m) to RT2 using the 1997 relative array
    #   geometry, then propagated with v = (-13.53, 17.04, 8.73) mm/yr
    'wsrt_rt2': EarthLocation.from_geocentric(3828734.055*u.m, 442732.850*u.m, 5064921.831*u.m),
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
ANTENNA_MOUNT = {
    'dwingeloo': ('altaz', 1.90),
    'effelsberg': ('altaz', 0.0103),
    'wsrt_rt2': ('equatorial', 4.95),
}


def get_mount(name):
    """Return (mount type, axis offset in m) for an antenna, (None, 0.0) if unknown."""
    return ANTENNA_MOUNT.get(name, (None, 0.0))
