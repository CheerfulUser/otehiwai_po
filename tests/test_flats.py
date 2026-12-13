import json
import numpy as np
from otehiwai_po.flats import exposure, sky_rate, filter_order, pointing, sun_altaz, capacity
from otehiwai_po.observatory import Telescope
from otehiwai_po.request import make_request
from otehiwai_po.results import write_result

M0, M1 = 61374.40, 61374.70
L = [1,2,5,10,20,30,60,120,180,300]


def dawn_night_end(t,alt=-12.0):
	"""The Sun rising through alt (deg) before M1, to a second."""
	lo, hi = M0 + 0.2,M1
	for _ in range(40):
		mid = 0.5 * (lo + hi)
		lo, hi = (mid,hi) if sun_altaz(t,mid)[0] < alt else (lo,mid)
	return hi


def test_flat_exposure_follows_an_exponential_sky():
	t, why = exposure(1000.0,0.01,32000.0)                       # dawn: brightening
	assert why is None and abs(t - np.log(1.32) / 0.01) < 1e-9 and t < 32.0
	t, why = exposure(1000.0,-0.01,32000.0)                      # dusk: fading, longer than the constant-sky 32 s
	assert why is None and abs(t - np.log(0.68) / -0.01) < 1e-9 and t > 32.0
	assert exposure(1000.0,-0.05,32000.0,max_s=300)[1] == 'max'   # fades before it gets there
	assert exposure(1e6,0.01,32000.0,min_s=1)[1] == 'min'          # too bright for the shortest exposure
	assert abs(exposure(1000.0,0.01,32000.0,dt_s=10)[0] - np.log(1 + 0.32 / np.exp(0.1)) / 0.01) < 1e-9   # the sky moved on 10 s
	assert exposure(1000.0,0.01,32000.0,ladder=L) == (20.0,None)          # 27.8 s rounded down: level under the target
	assert exposure(1e6,0.01,32000.0,min_s=1,ladder=L)[1] == 'min'


def test_sky_rate_from_the_flats_taken():
	s = 0.004
	flats = [{'mid_s': m,'exptime_s': 5.0,'level_adu': 5.0 * 2000 * np.exp(s * m)} for m in (0.0,30.0,60.0)]
	r, s_fit = sky_rate(flats)
	assert abs(s_fit - s) < 1e-9 and abs(r - 2000 * np.exp(s * 60)) < 1e-6
	assert sky_rate(flats[:1])[1] is None


def test_filter_priority_from_master_records():
	assert filter_order(['g','r','i']) == ['g','r','i']
	rec = {'g': {'age_days': 3,'noise': 0.002},'r': {'age_days': 40,'noise': 0.004},'i': {'age_days': 10,'noise': 0.001}}
	assert filter_order(['g','r','i'],rec)[0] == 'r'                    # oldest and noisiest first
	assert filter_order(['g','r','z'],rec)[0] == 'z'                    # no master at all: first


def test_flat_pointing_is_antisolar_near_the_zenith():
	t = Telescope('bc')
	p = pointing(t,M1 + 0.01,20.0)
	assert p['alt_deg'] == 70.0 and abs(((p['az_deg'] - sun_altaz(t,M1 + 0.01)[1]) % 360) - 180) < 1e-6


def test_flats_that_fit_in_the_twilight():
	sky = lambda f, t: (2e5 * np.exp(-0.01 * t),-0.01)   # dusk: fading 1 % a second; a 1 s flat from 190 s
	cap = capacity(['g','r'],{'g': 10,'r': 10},0.0,260.0,sky,32000.0,1,{'g': 60,'r': 60},L,5.0,lambda a, b: 3.0)
	assert cap['usable']['g'][0] == 190.0   # the shortest exposure sets the start
	seq = cap['sequence']
	assert [q['filter'] for q in seq] == ['g','r'] and all(e in L and e <= 60 for q in seq for e in q['exptimes_s'])
	assert seq[1]['start_s'] >= seq[0]['end_s'] + 3.0   # the filter change between them
	assert cap['count']['g'] == 10 and 0 < cap['count']['r'] < 10   # the window ends during r
	short = capacity(['r','g'],{'g': 10,'r': 10},0.0,260.0,sky,32000.0,1,{'g': 60,'r': 60},L,5.0,lambda a, b: 3.0)
	assert short['count']['r'] == 10   # priority: the first filter keeps its flats


def test_flats_then_darks_on_the_bc(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	req = make_request('look','A',[{'filter': 'r','exptime': 60,'count': 1}],5,ra=60.0,dec=-60.0)
	json.dump({'telescope': 'bc','date': '2026-11-30','night_mjd': [M0,dawn_night_end(Telescope('bc'))],'built_mjd': M0,'requests': [req],'errors': {}},
			  open(tmp_path / 'pool_bc.json','w'))
	view = tmp_path / 'view'
	view.mkdir()
	r = Runner('bc',str(tmp_path / 'pool_bc.json'),str(view),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),work=str(tmp_path))

	def at(mjd):
		t = Time(mjd,format='mjd').unix
		json.dump({'updated_utc': datetime.fromtimestamp(t,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 5,'wind_gust_kmh': 8,
				   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
		return r.step(t)
	assert at(M0 + 0.1)['action'] == 'open_dome'
	assert at(M0 + 0.1 + 30 / 86400)['action'] == 'start'
	cleared = at(M0 + 0.15)   # science done well before dawn: wait for the flats (dome kept open), darks after them
	assert cleared['action'] == 'idle' and 'sky flats from' in cleared['reason'] and cleared['flats']['status'] == 'waiting'
	early = at(r.dsp.mjd1 + 60 / 86400)   # Sun at -12 deg: too dark for a 60 s r flat yet
	f = early['flats']
	assert early['action'] == 'idle' and f['status'] == 'waiting' and f['sets'][0]['fits'] == 10
	pt = f['sequence'][0]['pointing']   # the field's RA and Dec at the set's planned start
	assert pt['zenith_offset_deg'] == 20.0 and pt['at_utc'] == f['sequence'][0]['start_utc'] and 0 <= pt['ra_deg'] < 360 and -90 <= pt['dec_deg'] <= 90
	first = Time(f['first_flat_utc']).mjd
	assert first > r.dsp.mjd1 and sun_altaz(r.tel,first)[0] < -6
	dawn = at(first)
	f = dawn['flats']
	assert dawn['action'] == 'flats' and f['active'] == 'calibration:flats-dawn-r' and f['pointing']['alt_deg'] == 70.0
	assert 30000 < f['target_adu'] < 33000 and f['exptime_s'] in L and f['exptime_s'] <= 60
	times = f['sequence'][0]['exptimes_s']
	for k in range(10):
		write_result(str(tmp_path / 'obs'),'bc','calibration:flats-dawn-r',k + 1,'good',filter='r',exptime_s=times[k],date='2026-11-30')
	closing = at(first + 300 / 86400)
	assert closing['flats']['status'] == 'done' and closing['action'] == 'close_dome'   # the dome closes before the darks
	after = at(first + 330 / 86400)
	assert after['action'] == 'calibrate'
	assert [x['exptime'] for x in after['calibration']['sets']] == sorted(set(times) | {60.0})   # the flats' standard times and the science's


def test_dome_opens_for_dusk_flats_and_follows_the_weather(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	req = make_request('look','A',[{'filter': 'r','exptime': 60,'count': 30}],5,ra=60.0,dec=-60.0)
	json.dump({'telescope': 'bc','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req],'errors': {}},open(tmp_path / 'pool_bc.json','w'))
	view = tmp_path / 'view'
	view.mkdir()
	r = Runner('bc',str(tmp_path / 'pool_bc.json'),str(view),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),work=str(tmp_path))

	def at(mjd,wind=5):
		t = Time(mjd,format='mjd').unix
		json.dump({'updated_utc': datetime.fromtimestamp(t,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': wind,'wind_gust_kmh': wind + 3,
				   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
		return r.step(t)
	r.load()
	sunset = r.sunset()
	before = at(sunset - 10 / 1440)
	assert before['action'] == 'idle' and 'dusk sky flats from' in before['reason'] and before['dome']['state'] == 'closed'
	assert at(sunset + 2 / 1440)['action'] == 'open_dome'   # open for the dusk flats
	first = Time(before['flats']['first_flat_utc']).mjd
	assert first > sunset + 5 / 1440 and sun_altaz(r.tel,first)[0] < -1   # too bright for a 0.1 s flat until then
	assert at(sunset + 2.5 / 1440)['action'] == 'idle'
	dusk = at(first)
	assert dusk['action'] == 'flats' and dusk['flats']['phase'] == 'dusk' and dusk['flats']['active'] == 'calibration:flats-dusk-r'
	# the night: observing, then a gale closes the dome; it opens again once the wind stand-down is over
	t = M0 + 0.05
	assert at(t)['action'] == 'start'   # the dome is already open from the flats
	gale = at(t + 1 / 1440,wind=80)
	assert gale['action'] == 'close_dome' and gale['tonight'][-1]['status'] == 'aborted'
	assert at(t + 1.5 / 1440,wind=80)['action'] == 'close'
	held = at(t + 5 / 1440)
	assert held['action'] == 'close'   # wind stand-down: still closed, with the opening ahead in the plan
	assert held['dome_plan'][0]['to'] == 'open' and held['dome_plan'][0]['why'] == 'observing begins again once the weather clears'
	assert at(t + 12 / 1440)['action'] == 'open_dome'
	assert at(t + 12.5 / 1440)['action'] == 'start'


def test_stale_weather_closes_through_the_whole_night(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	req = make_request('look','A',[{'filter': 'r','exptime': 60,'count': 30}],5,ra=60.0,dec=-60.0)
	view = tmp_path / 'view'
	view.mkdir()

	def runner(tel,tag):
		json.dump({'telescope': tel,'date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req],'errors': {}},open(tmp_path / f'pool_{tel}.json','w'))
		work = tmp_path / tag
		work.mkdir()
		return Runner(tel,str(tmp_path / f'pool_{tel}.json'),str(view),str(work / 'web'),str(work / 'h.jsonl'),str(work / 'obs'),work=str(work))

	def at(r,mjd,age):
		t = Time(mjd,format='mjd').unix
		json.dump({'updated_utc': datetime.fromtimestamp(t - age,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 5,'wind_gust_kmh': 8,
				   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
		return r.step(t)

	for tel in ('moa','bc'):
		r = runner(tel,tel)
		r.load()
		for k, mjd in enumerate((r.sunset() - 10 / 1440,r.sunset() + 1 / 1440,M0 + 0.1)):   # before and after sunset (dusk flats waiting on the B&C), and at night
			out = at(r,mjd,660)
			assert out['action'] == 'close' and 'weather state 66' in out['reason'][0] and out['dome']['state'] == 'closed', (tel,k,out['action'],out['reason'])
		assert at(r,M0 + 0.11,540)['action'] == 'open_dome'   # 9 min old still counts as live
		assert at(r,M0 + 0.11 + 30 / 86400,60)['action'] == 'start'
		shut = at(r,M0 + 0.112,660)   # the feed stops while observing
		assert shut['action'] == 'close_dome' and shut['tonight'][-1]['status'] == 'aborted'
		assert at(r,M0 + 0.113,700)['action'] == 'close'
