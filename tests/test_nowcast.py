import json
import numpy as np
from astropy.time import Time

from otehiwai_po.conditions import Conditions, SkyMap, live_conditions
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.observatory import Telescope, night_bounds
from otehiwai_po.run import Runner


def _make_request(rid='req1', mag=19.8, snr=10.0, count=2, prio=3, ra=60.0, dec=-44.0):
	return {
		'id': rid,
		'name': f'Target-{rid}',
		'programme': 'fink',
		'priority': prio,
		'ra': ra,
		'dec': dec,
		'magnitude': mag,
		'visits': 1,
		'exposures': [{'filter': 'R', 'exptime': 60, 'count': count, 'snr_target': snr}],
	}


def test_seeing_nowcast_disabled_by_default_and_opt_in_only():
	from copy import deepcopy
	from otehiwai_po.observatory import load_config

	tel = Telescope('moa')
	m0, m1 = night_bounds(tel, '2026-12-10')
	mjd = 0.5 * (m0 + m1)
	req = _make_request(mag=20.2, snr=10.0, count=1)

	# Default production config keeps continuous seeing exposure resizing OFF
	cfg_default = load_config('programmes.json')
	assert cfg_default['dispatch']['nowcast']['resize_exposures'] is False
	dsp_def = Dispatcher(tel, [req], m0, m1, cfg_default)
	cond_sharp = Conditions(True, [], nowcast={'seeing': {'eps0_zenith_05um_arcsec': {'p50': 1.15}}})
	cond_poor = Conditions(True, [], nowcast={'seeing': {'eps0_zenith_05um_arcsec': {'p50': 3.10}}})
	assert dsp_def.decide(mjd, cond_sharp)['exposures'][0][1] == dsp_def.decide(mjd, cond_poor)['exposures'][0][1]

	# Opt-in resize_exposures=True still works if explicitly requested in tests
	cfg_opt = deepcopy(cfg_default)
	cfg_opt['dispatch']['nowcast']['resize_exposures'] = True
	dsp_opt = Dispatcher(tel, [req], m0, m1, cfg_opt)
	dec_sharp = dsp_opt.decide(mjd, cond_sharp)
	dec_poor = dsp_opt.decide(mjd, cond_poor)
	assert dec_poor['exposures'][0][1] > dec_sharp['exposures'][0][1]
	assert dec_poor['cloud_plan']['R']['basis'] == 'seeing+calculator'


def test_imminent_wind_and_rain_nowcast_holds_starts_and_weights_short_blocks():
	tel = Telescope('moa')
	m0, m1 = night_bounds(tel, '2026-12-10')
	mjd = 0.5 * (m0 + m1)
	# Two identical-priority targets at the same coordinates: one short (1x30s), one long (6x300s = 30+ min)
	short_req = {
		'id': 'short', 'name': 'Short-Visit', 'programme': 'look', 'priority': 3,
		'ra': 75.0, 'dec': -44.0, 'visits': 1,
		'exposures': [{'filter': 'R', 'exptime': 60, 'count': 1}],
	}
	long_req = {
		'id': 'long', 'name': 'Long-Visit', 'programme': 'look', 'priority': 3,
		'ra': 75.0, 'dec': -44.0, 'visits': 1,
		'exposures': [{'filter': 'R', 'exptime': 300, 'count': 6}],
	}
	dsp = Dispatcher(tel, [long_req, short_req], m0, m1)

	# Rising 30-60 min wind closure probability (85% by 30-60 min, only 10% in 5 min): short block survives much better
	cond_ramp = Conditions(True, [], nowcast={
		'rain': {'p': {'5': 0.02, '15': 0.05, '30': 0.10, '60': 0.15}},
		'wind': {'telescopes': {'moa': {'p_close': {'5': 0.10, '15': 0.35, '30': 0.85, '60': 0.92}}}},
	})
	f, merit, info = dsp.candidates(mjd, cond_ramp)
	assert f.all()
	assert info['p_weather_survive'][1] > info['p_weather_survive'][0] * 2.5

	# Imminent 5-min wind closure risk (>= 80%): holds new starts cleanly
	cond_imminent = Conditions(True, [], nowcast={
		'wind': {'telescopes': {'moa': {'p_close': {'5': 0.86, '15': 0.92, '30': 0.95, '60': 0.97}}}},
	})
	dec = dsp.decide(mjd, cond_imminent)
	assert dec['action'] == 'idle'
	assert 'imminent wind closure risk' in dec['reason']


def test_sky_survival_npz_and_gale_lull_reopen_guard(tmp_path):
	tel = Telescope('moa')
	m0, m1 = night_bounds(tel, '2026-12-10')
	mjd = 0.5 * (m0 + m1)
	now_s = float(Time(mjd, format='mjd').unix)
	utc_iso = Time(mjd, format='mjd').isot[:19] + 'Z'

	viewer = tmp_path / 'viewer'
	(viewer / 'clouds').mkdir(parents=True)
	(viewer / 'history').mkdir(parents=True)

	# Write live weather (currently open at 32 km/h)
	(viewer / 'weather_state.json').write_text(json.dumps({
		'updated_utc': utc_iso,
		'wind_speed_kmh': 32.0, 'wind_gust_kmh': 41.0,
		'humidity_pct': 62.0, 'temperature_c': 7.5, 'rain_rate_mm_h': 0.0,
	}))

	# Write clear sky_planes.npz + learned sky_survival.npz where north half has high survival (0.92) and south half low (0.12)
	N = 64
	plane = np.full((1, N, N), 10, dtype=np.uint8)  # opacity = 10/250 = 0.04 (clear now everywhere)
	np.savez_compressed(viewer / 'clouds' / 'sky_planes.npz', plane=plane, utc_s=np.array([now_s]), zmax=70.0)

	p15 = np.full((N, N), 230, dtype=np.uint8)  # 230/250 = 0.92 north
	p15[N // 2:, :] = 30                        # 30/250 = 0.12 south (approaching cloud bank)
	exp_t = np.full((N, N), 480, dtype=np.uint16)
	exp_t[N // 2:, :] = 60
	np.savez_compressed(
		viewer / 'clouds' / 'sky_survival.npz',
		expected_clear_tenths=exp_t, utc_s=np.float64(now_s), zmax=np.float32(70.0),
		p_clear_5=p15, p_clear_10=p15, p_clear_15=p15, p_clear_30=p15, p_clear_60=p15,
	)

	# Write nowcast_state.json with low 15-min safe-reopen probability (0.18 < 0.35)
	(viewer / 'nowcast_state.json').write_text(json.dumps({
		'updated_utc': utc_iso,
		'rain': {'status': 'dry', 'p': {'5': 0.01, '15': 0.02, '30': 0.03, '60': 0.05}},
		'wind': {'telescopes': {'moa': {
			'p_close': {'5': 0.30, '15': 0.68, '30': 0.80, '60': 0.88},
			'p_safe_reopen': {'15': 0.18, '30': 0.10},
		}}},
		'seeing': {'eps0_zenith_05um_arcsec': {'p50': 1.75}},
	}))

	cond = live_conditions(str(viewer), tel.closure, now_s)
	assert cond.open is True
	assert cond.sky is not None and len(cond.sky.survival_p) == 5
	# North target (az=0, alt=60) has much higher clear probability than South target (az=180, alt=60)
	p_north = float(cond.clear_probability(np.array([60.0]), np.array([0.0]), 900.0)[0])
	p_south = float(cond.clear_probability(np.array([60.0]), np.array([180.0]), 900.0)[0])
	assert p_north > 0.85 and p_south < 0.20

	# Runner with closed dome refuses to open into a brief wind lull when p_safe_reopen_15m = 0.18 < 0.35
	pool_path = tmp_path / 'pool_moa.json'
	pool_path.write_text(json.dumps({
		'telescope': 'moa', 'date': '2026-12-10', 'night_mjd': [m0, m1],
		'built_mjd': m0, 'requests': [_make_request()], 'errors': {},
	}))
	(tmp_path / 'work').mkdir(parents=True, exist_ok=True)
	runner = Runner('moa', str(pool_path), str(viewer), str(tmp_path / 'out'), work=str(tmp_path / 'work'))
	out = runner.step(now_s=now_s)
	assert out['action'] == 'idle'
	assert 'wind lull unlikely to hold' in out['reason']
