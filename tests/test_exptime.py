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
	assert Telescope('moa').exptime(19.0,10,'I') is None            # no I model (plan falls back to the magnitude relation)


def test_moa_detector_model():
	tel = Telescope("moa")
	assert tel.detector['bands']['R']['zp0_1adu_s'] == 24.048
	# a 300 s MOA-R exposure at the median sky and seeing reaches S/N 10 near 21st magnitude
	m10 = limiting_magnitude(10, 300, 'R', tel.detector)
	assert 20.5 < m10 < 21.8, m10
	assert tel.exptime(19.0, 10, 'R') < tel.exptime(20.0, 10, 'R')
	assert tel.exptime(19.0, 10, 'I') is None


def test_plan_informs_every_telescope():
	from otehiwai_po.exptime import plan, exposures
	moa = Telescope('moa')
	bright = plan(moa,'R',14.0,10)
	faint = plan(moa,'R',21.5,10)
	assert bright['basis'] == 'model' and bright['exptime'] < 60 and bright['snr'] >= 10
	assert faint['limit'] == 'max' and faint['exptime'] == 300 and faint['snr'] < 10
	assert plan(moa,'R',10.0,10)['limit'] == 'min'
	# trailing cap for a mover
	assert plan(moa,'R',16.0,10,rate=10.0)['exptime'] <= 60 * moa.max_trail_arcsec / 10.0 + 1
	# no magnitude: depth target
	d = plan(moa,'R',None,5,depth_mag=22.0)
	assert d['basis'] == 'depth' and 100 <= d['exptime'] <= 300
	# no model for the band: the original relation, still from the magnitude
	assert plan(moa,'I',18.0,10)['basis'] == 'rough'
	# exposure lists carry the predicted S/N
	ex = exposures(moa,['R','V'],15.0,10,block_s=900)
	assert all('snr' in e and e['count'] >= 1 for e in ex)
	ex_bc = exposures(BC,['g','r','i'],19.0,10,count=1)
	assert all(e['basis'] == 'model' for e in ex_bc)
