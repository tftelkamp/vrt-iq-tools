#!/usr/bin/env python3

# Copyright 2026 by Thomas Telkamp
#
# SPDX-License-Identifier: MIT

import sys
import os
import time

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

from astropy.time import Time
from astropy.table import Table
from astropy.coordinates import AltAz, ICRS, ITRS, GCRS
from astropy.coordinates import SkyCoord, EarthLocation
import astropy.units as u
from astropy.units import Quantity
import astropy.constants

import spiceypy as spice
import spiceypy

import zmq
from argparse import ArgumentParser

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from antennas import ANTENNA_TABLE, SPEED_OF_LIGHT, get_mount, axis_offset_path, print_mounts

def azel_to_itrs(name, az, el):
	"""ITRS unit vector for an azimuth (from north, through east) and elevation at an antenna."""
	loc = ANTENNA_TABLE[name]
	lat, lon = loc.lat.rad, loc.lon.rad
	east = np.array([-np.sin(lon), np.cos(lon), 0.0])
	north = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
	up = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])
	return np.cos(el)*np.sin(az)*east + np.cos(el)*np.cos(az)*north + np.sin(el)*up

def axis_offset_delta(azlsta1, azlsta2):
	"""Axis offset contribution to w (m): extra path at antenna 2 minus antenna 1,
	from the azlcpo states of the target seen from each antenna."""
	return (axis_offset_path(ant2_name, azel_to_itrs(ant2_name, azlsta2[1], azlsta2[2])) -
		axis_offset_path(ant1_name, azel_to_itrs(ant1_name, azlsta1[1], azlsta1[2])))

parser = ArgumentParser(description="Fringe stopper for vrt_correlate")
parser.add_argument('-l', '--list', action='store_true', help='List all available antennas')
parser.add_argument("-k", "--kernelfile", help="SPICE kernel file to use")
parser.add_argument("-d", "--kerneldir", help="SPICE default kernels directory", default="~/kernels")
args = parser.parse_args()

if args.list:
	print("Available antennas:")
	for ant_name in sorted(ANTENNA_TABLE.keys()):
	    print(f"  - {ant_name}")
	exit(0)

kernel_dir = args.kerneldir
kernel_file = args.kernelfile

# SPICE kernels
spiceypy.furnsh(kernel_dir+"/naif0012.tls")
spiceypy.furnsh(kernel_dir+"/de440s.bsp")
spiceypy.furnsh(kernel_dir+"/pck00011.tpc")
spiceypy.furnsh(kernel_dir+"/earth_latest_high_prec.bpc")
# spiceypy.furnsh(kernel_dir+"/mar097.bsp")
# spiceypy.furnsh(kernel_dir+"/jup346.bsp")
# spiceypy.furnsh(kernel_dir+"/dwingeloo.fk")
# spiceypy.furnsh(kernel_dir+"/dwingeloo.bsp")

if (kernel_file):
    spiceypy.furnsh(kernel_file)

port = 70001
context = zmq.Context()
socket = context.socket(zmq.ROUTER)
socket.bind ("tcp://*:{0}".format(port))

while True:
	#  Wait for next request from client
	parts = socket.recv_multipart()
	identity = parts[0]
	message = parts[1]

	received_fields = message.rstrip().split()

	print(received_fields)

	type = int(received_fields[0])

	if (type == 0):

		ant1_name = (received_fields[1]).decode("utf-8").rstrip()
		ant2_name = (received_fields[2]).decode("utf-8").rstrip()
		object_name = b' '.join(received_fields[3:]).decode("utf-8").rstrip()

		if ant1_name in ANTENNA_TABLE:
		    earth_loc1 = ANTENNA_TABLE[ant1_name]
		    ant1_xyz = earth_loc1.get_itrs()
		else:
			print(f"Error: Location '{ant1_name}' not found in the table.")
			print(f"\nAvailable locations:")
			for ant_name in sorted(ANTENNA_TABLE.keys()):
			    print(f"  - {ant_name}")
			to_send = "{0:d}".format(1);
			socket.send_multipart([identity, to_send.encode()])
			continue

		if ant2_name in ANTENNA_TABLE:
		    earth_loc2 = ANTENNA_TABLE[ant2_name]
		    ant2_xyz = earth_loc2.get_itrs()
		else:
			print(f"Error: Location '{ant2_name}' not found in the table.")
			print(f"\nAvailable locations:")
			for ant_name in sorted(ANTENNA_TABLE.keys()):
			    print(f"  - {ant_name}")
			to_send = "{0:d}".format(1);
			socket.send_multipart([identity, to_send.encode()])
			continue

		[dim, radii] = spiceypy.bodvrd("EARTH", "RADII", 3)
		flattening = (radii[0]-radii[2])/radii[0];

		obs1 = spiceypy.georec(earth_loc1.lon.rad, earth_loc1.lat.rad, earth_loc1.height.value/1000, radii[0], flattening)
		obs2 = spiceypy.georec(earth_loc2.lon.rad, earth_loc2.lat.rad, earth_loc2.height.value/1000, radii[0], flattening)

		print_mounts(ant1_name, ant2_name)
		have_axis_offsets = get_mount(ant1_name)[1] != 0.0 or get_mount(ant2_name)[1] != 0.0

		initialized = True;

	elif (type == 1):

		if (not initialized):
			print("Not initialized!");
			to_send = "{0:d}".format(1);
			socket.send_multipart([identity, to_send.encode()])
			continue

		int_seconds = received_fields[1];
		frac_seconds = received_fields[2];

		unix_time = float(int_seconds)+float(frac_seconds)/1e12
		print(unix_time)
		fringe_time = Time(unix_time, format='unix');

		timestamp = Time(Time(fringe_time, precision=6).isot, precision=6)
		print("Received request for:", timestamp.isot)

		et = spiceypy.str2et( str(timestamp.isot) )
		try:
			[azlsta,lt] = spiceypy.azlcpo("ELLIPSOID", object_name, et, "CN+S", False, True, obs1, "EARTH", "ITRF93")
		except:
			print("Loading " + object_name + " failed")
			print("Not initialized!");
			to_send = "{0:d}".format(1);
			socket.send_multipart([identity, to_send.encode()])
			continue
		# [state, lt] = spiceypy.spkcpo(object_name, et, "J2000", "OBSERVER", "CN+S", obs1, "EARTH", "ITRF93")
		v1 = 1000*azlsta[3]
		d1 = 1000*azlsta[0]
		azlsta1 = azlsta

		[azlsta,lt] = spiceypy.azlcpo("ELLIPSOID", object_name, et, "CN+S", False, True, obs2, "EARTH", "ITRF93")
		# [state, lt] = spiceypy.spkcpo(object_name, et, "J2000", "OBSERVER", "CN+S", obs2, "EARTH", "ITRF93")
		v2 = 1000*azlsta[3]
		d2 = 1000*azlsta[0]
		azlsta2 = azlsta

		# Retarded baseline: data are time tagged at antenna 1, and the
		# wavefront received there at et reaches antenna 2 at et + tau, with
		# tau = (d2(et + tau) - d1(et))/c. The CN+S ranges are light time
		# corrected for the given reception epoch, so evaluating antenna 2 at
		# et + tau0 is enough: the remaining error is (v2/c)^2 * tau.
		tau0 = (d2 - d1)/SPEED_OF_LIGHT
		[azlsta2_ret, lt] = spiceypy.azlcpo("ELLIPSOID", object_name, et + tau0, "CN+S", False, True, obs2, "EARTH", "ITRF93")
		d2_ret = 1000*azlsta2_ret[0]
		v2_ret = 1000*azlsta2_ret[3]
		retarded = d2_ret - d2

		baseline_projected_w = d2_ret - d1
		baseline_projected_w_dot = v2_ret*(1.0 + (v2 - v1)/SPEED_OF_LIGHT) - v1

		# The delay model includes the antenna axis offsets, so w is the
		# delta range plus the axis offset term; its rate from +-1 s.
		axis_offset = 0.0
		if have_axis_offsets:
			axis_offset = axis_offset_delta(azlsta1, azlsta2)
			axis_offset_dt = []
			for dt in (-1.0, 1.0):
				[azlsta1_dt, lt] = spiceypy.azlcpo("ELLIPSOID", object_name, et+dt, "CN+S", False, True, obs1, "EARTH", "ITRF93")
				[azlsta2_dt, lt] = spiceypy.azlcpo("ELLIPSOID", object_name, et+dt, "CN+S", False, True, obs2, "EARTH", "ITRF93")
				axis_offset_dt.append(axis_offset_delta(azlsta1_dt, azlsta2_dt))
			baseline_projected_w += axis_offset
			baseline_projected_w_dot += (axis_offset_dt[1] - axis_offset_dt[0])/2.0

		baseline_projected_v = 0
		baseline_projected_u = 0

		to_send = "{0:d},{1:d},{2:d},{3:.12e},{4:.12e},{5:.12e},{6:.12e}".format(
			0,
			int(int_seconds),
			int(frac_seconds),
			baseline_projected_w,
			baseline_projected_w_dot,
			baseline_projected_u,
			baseline_projected_v
		)

		print("Retarded baseline term [m]: {0:.6f}".format(retarded))
		print("Axis offset term [m]: {0:.6f}".format(axis_offset))
		print("Responding:",to_send)

		socket.send_multipart([identity, to_send.encode()])


