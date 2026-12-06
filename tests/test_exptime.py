import numpy as np
from otehiwai_po.observatory import Telescope
from otehiwai_po.exptime import snr, exptime, limiting_magnitude

BC = Telescope('bc')


def test_limits_match_measured_table():
	# mjo_notes 2026-12-06_octans_detection_limits.md, median conditions, airmass 1.2: 5 sigma in 120 s g 20.20, r 20.04, i 19.91
	for band, m5 in (('g',20.20),('r',20.04),('i',19.91)):
		assert abs(limiting_magnitude(5,120,band,BC.detector) - m5) < 0.02


def test_exptime_inverts_snr():
	for band in ('g','r','i'):
		for mag in (15.0,18.5,20.5):
			t = exptime(mag,10,band,BC.detector)
			assert abs(snr(mag,t,band,BC.detector) - 10) < 1e-6


def test_conditions_and_airmass():
	t0 = BC.exptime(19.0,10,'g')
	assert BC.exptime(19.0,10,'g',sky_mag=22.0) < t0            # darker sky, shorter
	assert BC.exptime(19.0,10,'g',fwhm_arcsec=4.0) > t0         # worse seeing, longer
	assert BC.exptime(19.0,10,'g',airmass=2.0) > t0             # extinction
	assert Telescope('moa').exptime(19.0,10,'I') is None            # no I model


def test_moa_detector_model():
	tel = Telescope("moa")
	assert tel.detector['bands']['R']['zp0_1adu_s'] == 24.048
	# a 300 s MOA-R exposure at the median sky and seeing reaches S/N 10 near 21st magnitude
	m10 = limiting_magnitude(10, 300, 'R', tel.detector)
	assert 20.5 < m10 < 21.8, m10
	assert tel.exptime(19.0, 10, 'R') < tel.exptime(20.0, 10, 'R')
	assert tel.exptime(19.0, 10, 'I') is None
