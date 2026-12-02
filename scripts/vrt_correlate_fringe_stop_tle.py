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

import csv

# Skyfield
from skyfield.api import EarthSatellite, load, wgs84, utc
from scipy.constants import c
from skyfield.api import utc

import zmq
from argparse import ArgumentParser

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from antennas import ANTENNA_TABLE, SPEED_OF_LIGHT, get_mount, axis_offset_path, print_mounts
from skyfield.framelib import itrs

def wavefront_w(t1):
	"""Delta range (m) of the wavefront that reaches antenna 1 at Skyfield
	time t1, computed in GCRS.

	The emission epoch follows from the light time to antenna 1, and the
	wavefront reaches antenna 2 at t1 + tau, after antenna 2 has moved with
	the Earth's rotation (retarded baseline). Returns (w, w with antenna 2
	kept at t1, w from geometric ranges at t1 without light time).
	"""
	r1 = site1.at(t1).position.m
	light_time = 0.0
	for _ in range(3):
		x_emit = source_sat.at(t1 - light_time/86400.0).position.m
		rho1 = np.linalg.norm(x_emit - r1)
		light_time = rho1/SPEED_OF_LIGHT
	r2 = site2.at(t1).position.m
	w_antenna2_fixed = np.linalg.norm(x_emit - r2) - rho1
	x_now = source_sat.at(t1).position.m
	w_geometric = np.linalg.norm(x_now - r2) - np.linalg.norm(x_now - r1)
	tau = w_antenna2_fixed/SPEED_OF_LIGHT
	for _ in range(2):
		rho2 = np.linalg.norm(x_emit - site2.at(t1 + tau/86400.0).position.m)
		tau = (rho2 - rho1)/SPEED_OF_LIGHT
	return rho2 - rho1, w_antenna2_fixed, w_geometric

def axis_offset_delta(t):
	"""Axis offset contribution to w (m) at Skyfield time t: extra path at
	antenna 2 minus antenna 1, from the direction to the satellite at each."""
	s1 = (source_sat - site1).at(t).frame_xyz(itrs).m
	s2 = (source_sat - site2).at(t).frame_xyz(itrs).m
	return axis_offset_path(ant2_name, s2) - axis_offset_path(ant1_name, s1)

parser = ArgumentParser(description="Fringe stopper for vrt_correlate")
parser.add_argument('-l', '--list', action='store_true', help='List all available antennas')

args = parser.parse_args()

if args.list:
	print("Available antennas:")
	for ant_name in sorted(ANTENNA_TABLE.keys()):
	    print(f"  - {ant_name}")
	exit(0)

port = 70001
context = zmq.Context()
socket = context.socket(zmq.ROUTER)
socket.bind ("tcp://*:{0}".format(port))

initialized = False;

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

		# Locations
		site1 = wgs84.latlon(earth_loc1.lat.deg, earth_loc1.lon.deg, earth_loc1.height.value)
		site2 = wgs84.latlon(earth_loc2.lat.deg, earth_loc2.lon.deg, earth_loc2.height.value)

		ts = load.timescale()

		print(object_name)

		max_days = 1.0 # download again once 1 day old
		filename = '/tmp/OMM-CATNR-{}.txt'.format(object_name)
		url = 'https://celestrak.org/NORAD/elements/gp.php?FORMAT=csv&CATNR={}'.format(object_name)

		if not load.exists(filename) or load.days_old(filename) >= max_days:
		    load.download(url, filename=filename)

		with load.open(filename, mode='r') as f:
		    data = list(csv.DictReader(f))

		try:
			sats = [EarthSatellite.from_omm(ts, fields) for fields in data]
		except:
			print("Loading " + object_name + " failed")
			print("Not initialized!");
			to_send = "{0:d}".format(1);
			socket.send_multipart([identity, to_send.encode()])
			continue

		print(sats)

		source_sat = sats[0]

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
		
		skyfield_ts = ts.from_astropy(fringe_time)

		# Delta range of the wavefront received at antenna 1 at this time,
		# with light time and retarded baseline; the rate from +-0.01 s, as
		# +-1 s is too coarse for a satellite pass.
		baseline_projected_w, w_antenna2_fixed, w_geometric = wavefront_w(skyfield_ts)
		retarded = baseline_projected_w - w_antenna2_fixed
		light_time = w_antenna2_fixed - w_geometric
		dt = 0.01
		baseline_projected_w_dot = (wavefront_w(skyfield_ts + dt/86400.0)[0] -
			wavefront_w(skyfield_ts - dt/86400.0)[0])/(2.0*dt)

		# The delay model includes the antenna axis offsets, so w is the
		# delta range plus the axis offset term; its rate from +-1 s.
		axis_offset = 0.0
		if have_axis_offsets:
			axis_offset = axis_offset_delta(skyfield_ts)
			axis_offset_min1sec = axis_offset_delta(ts.from_astropy(fringe_time - 1*u.s))
			axis_offset_plus1sec = axis_offset_delta(ts.from_astropy(fringe_time + 1*u.s))
			baseline_projected_w += axis_offset
			baseline_projected_w_dot += (axis_offset_plus1sec - axis_offset_min1sec)/2.0

		baseline_projected_v = 0; #north_itrs.xyz.T.dot(baseline_itrs).value
		baseline_projected_u = 0; #east_itrs.xyz.T.dot(baseline_itrs).value

		to_send = "{0:d},{1:d},{2:d},{3:.12e},{4:.12e},{5:.12e},{6:.12e}".format(
			0,
			int(int_seconds),
			int(frac_seconds),
			baseline_projected_w,
			baseline_projected_w_dot,
			baseline_projected_u,
			baseline_projected_v
		)

		print("Light time term [m]: {0:.6f}".format(light_time))
		print("Retarded baseline term [m]: {0:.6f}".format(retarded))
		print("Axis offset term [m]: {0:.6f}".format(axis_offset))
		print("Responding:",to_send)

		socket.send_multipart([identity, to_send.encode()])


