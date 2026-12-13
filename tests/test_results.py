import json
import numpy as np
from otehiwai_po.observatory import Telescope, night_bounds
from otehiwai_po.request import make_request
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.conditions import Conditions
from otehiwai_po.history import History
from otehiwai_po.results import write_result, read_new, obs_path

TEL = Telescope('moa')
M0, M1 = night_bounds(TEL,'2026-11-30')


def test_nightly_file_appended_and_read_once(tmp_path):
	root = str(tmp_path)
	p = write_result(root,'moa','look:A',1,'good',filter='R',exptime_s=60,metrics={'fwhm_arcsec': 2.1},date='2026-12-08')
	assert p == obs_path(root,'moa','2026-12-08') and p.endswith('moa/2026-12-08_moa_obs.json')
	seen = set()
	assert len(read_new(p,seen)) == 1 and read_new(p,seen) == []
	write_result(root,'moa','look:A',2,'bad',reason='cloud',date='2026-12-08')
	d = json.load(open(p))
	d['exposures'].append({'status': 'good'})   # invalid entry: skipped
	json.dump(d,open(p,'w'))
	new = read_new(p,seen)
	assert [r['exposure'] for r in new] == [2] and len(json.load(open(p))['exposures']) == 3


def test_reported_good_time_is_charged_exactly():
	h = History()
	r = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 3}],5,ra=60.0,dec=-60.0)
	d = Dispatcher(TEL,[r],M0,M1,history=h)
	dec = d.decide(M0 + 0.1,Conditions())
	d.record(dec,M0 + 0.11,3,'done',n_good=2,good_s=120.0)   # one of three exposures bad
	b = [x for x in h.records if x['kind'] == 'block'][0]
	assert b['n_good'] == 2 and b['open_s'] == 120.0
	assert not [x for x in h.records if x['kind'] == 'visit']   # the visit needs its third good exposure



def test_engineering_exposures_booked_to_mjo_e00_not_scheduled(tmp_path):
	import os
	from otehiwai_po.observatory import load_config
	from otehiwai_po.pool import build
	from otehiwai_po.run import Runner
	from otehiwai_po.dispatch import Dispatcher
	cfg = load_config('programmes.json')
	assert cfg['programmes']['engineering']['programme_id'] == 'MJO-E00' and cfg['programmes']['engineering']['scheduled'] is False
	# booking: a runner with an empty pool reads two engineering frames, one good
	pool = {'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [],'errors': {}}
	json.dump(pool,open(tmp_path / 'pool_moa.json','w'))
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'))
	r.load()
	write_result(str(tmp_path / 'obs'),'moa','engineering:focus-run',1,'good',exptime_s=30,date='2026-11-30')
	write_result(str(tmp_path / 'obs'),'moa','engineering:focus-run',2,'bad',reason='test',exptime_s=30,date='2026-11-30')
	r.ingest(M0 + 0.1)
	assert r.dsp.used['engineering'] == 30.0
	assert r.dsp.history.time_used()['engineering']['open_s'] == 30.0
	# kept out of the share balance: a science programme's share weight ignores it
	d = Dispatcher(TEL,[make_request('look','A',[{'filter': 'R','exptime': 60,'count': 1}],5,ra=60.0,dec=-60.0)],M0,M1,
				   dict(cfg,programmes={**cfg['programmes'],'look': dict(cfg['programmes']['look'],share=1.0)}))
	d.used = {'engineering': 5000.0,'look': 100.0}
	assert d.programme_weights(M0 + 0.1)[0][0] == 1.0


def test_finished_block_keeps_its_conditions_and_position(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	req = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 2}],5,ra=60.0,dec=-60.0)
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	view = tmp_path / 'view'
	view.mkdir()

	def at(mjd):   # weather fresh and calm at mjd; the runner stepped at mjd
		t = Time(mjd,format='mjd').unix
		json.dump({'updated_utc': datetime.fromtimestamp(t,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 5,'wind_gust_kmh': 8,
				   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
		return r.step(t)
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(view),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),work=str(tmp_path))
	assert at(M0 + 0.1)['action'] == 'open_dome'   # the dome opens first, then the block starts
	first = at(M0 + 0.1 + 30 / 86400)
	assert first['action'] == 'start'
	at(M0 + 0.1 + 90 / 86400)
	done = at(M0 + 0.1 + 0.05)   # well after the block's end: booked as done
	e = done['tonight'][-1]
	assert e['status'] == 'done' and e['ra_deg'] == 60.0 and e['dec_deg'] == -60.0 and e['reason'] is None
	assert len(e['samples']) >= 2 and e['samples'][0]['wind_kmh'] == 5 and e['samples'][0]['alt_deg'] > 0
	assert e['start_utc'] < e['end_utc']


def test_darks_queue_once_the_science_queue_clears(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	req = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 2}],5,ra=60.0,dec=-60.0)
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	view = tmp_path / 'view'
	view.mkdir()
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(view),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),work=str(tmp_path))

	def at(mjd,wind=5):
		t = Time(mjd,format='mjd').unix
		json.dump({'updated_utc': datetime.fromtimestamp(t,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': wind,'wind_gust_kmh': wind + 3,
				   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
		return r.step(t)
	assert at(M0 + 0.1)['action'] == 'open_dome'
	first = at(M0 + 0.1 + 30 / 86400)
	assert first['action'] == 'start' and first['calibration']['status'] == 'none'   # nothing completed yet: no darks
	closing = at(M0 + 0.15,wind=80)   # the one block completed, the queue empty, a gale: close the dome, then darks
	assert closing['action'] == 'close_dome' and closing['tonight'][-1]['status'] == 'done' and not closing['queue']
	cleared = at(M0 + 0.15 + 30 / 86400,wind=80)
	c = cleared['calibration']
	assert cleared['action'] == 'calibrate' and c['active'] == 'calibration:darks-60s'
	assert [(x['exptime'],x['count'],x['done'],x['status']) for x in c['sets']] == [(60.0,10,0,'pending')]
	for k in range(10):
		write_result(str(tmp_path / 'obs'),'moa','calibration:darks-60s',k + 1,'good',filter='dark',exptime_s=60,date='2026-11-30')
	after = at(M0 + 0.15 + 60 / 86400)
	assert after['calibration']['status'] == 'done' and after['action'] == 'close'   # darks done; the gale's wind stand-down holds it closed


def test_moving_targets_tracks_in_the_schedule(tmp_path):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	m = list(M0 + np.arange(0,0.32,10 / 1440))
	track = {'mjd': m,'ra': [60.0 + 0.01 * k for k in range(len(m))],'dec': [-60.0] * len(m)}
	req = make_request('neo','N1',[{'filter': 'R','exptime': 30,'count': 2}],0,track=track,too=True)
	fixed = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 1}],5,ra=70.0,dec=-60.0)
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req,fixed],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	view = tmp_path / 'view'
	view.mkdir()
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(view),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),work=str(tmp_path))
	t = Time(M0 + 0.1,format='mjd').unix
	json.dump({'updated_utc': datetime.fromtimestamp(t,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 5,'wind_gust_kmh': 8,
			   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(view / 'weather_state.json','w'))
	out = r.step(t)
	tr = out['tracks'].get('neo:N1')
	assert tr and tr['mjd'][0] <= M0 + 0.1 <= tr['mjd'][-1] + 1e-6 and 'look:A' not in out['tracks']   # fixed targets need none
	assert all(b - a > 15 / 1440 for a, b in zip(tr['mjd'][:-2],tr['mjd'][1:-1]))   # thinned to about 20 min


def test_simulated_stream_kept_apart_from_the_real_one(tmp_path):
	import os
	from otehiwai_po.run import Runner
	pool = {'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [],'errors': {}}
	json.dump(pool,open(tmp_path / 'pool_moa.json','w'))
	runs = {src: Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),source=src)
			for src in ('real','sim')}
	for r in runs.values():
		r.load()
	# a simulated engineering frame: read by the simulated stream only, booked to its own observing record
	write_result(str(tmp_path / 'obs'),'moa','engineering:focus-run',1,'good',exptime_s=30,date='2026-11-30',source='sim')
	for r in runs.values():
		r.ingest(M0 + 0.1)
	assert runs['sim'].dsp.used.get('engineering') == 30.0 and not runs['real'].dsp.used.get('engineering')
	assert runs['sim'].history_path.endswith('h_sim.jsonl') and runs['real'].history_path.endswith('h.jsonl')
	assert runs['sim'].state_path.endswith('state_moa_sim.json') and runs['real'].state_path.endswith('state_moa.json')
	assert runs['sim'].results_path().endswith(os.path.join('moa','sim','2026-11-30_moa_obs.json'))
	# each writes its own schedule: the simulated one under <out>/moa/sim/, marked as the simulated stream
	from datetime import datetime, timezone
	from astropy.time import Time
	json.dump({'updated_utc': datetime.fromtimestamp(Time(M0 + 0.1,format='mjd').unix,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 5,
			   'wind_gust_kmh': 8,'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(tmp_path / 'weather_state.json','w'))
	outs = {src: r.step(Time(M0 + 0.1,format='mjd').unix) for src, r in runs.items()}
	assert outs['sim']['stream'] == 'sim' and outs['real']['stream'] == 'real'
	assert (tmp_path / 'web' / 'moa' / 'sim' / '2026-11-30_moa_schedule.json').exists() and (tmp_path / 'web' / 'moa' / '2026-11-30_moa_schedule.json').exists()



def _runner_with_two_targets(tmp_path):
	"""A MOA runner with two queued targets, A first, and clear calm weather written for any time."""
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.run import Runner
	reqs = [make_request('look','A',[{'filter': 'R','exptime': 60,'count': 2}],2,ra=60.0,dec=-60.0),
			make_request('look','B',[{'filter': 'R','exptime': 30,'count': 2}],5,ra=75.0,dec=-62.0)]
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': reqs,'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'))

	def at(mjd,status=None):
		t = Time(mjd,format='mjd')
		stamp = datetime.fromtimestamp(t.unix,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
		json.dump({'updated_utc': stamp,'wind_speed_kmh': 5,'wind_gust_kmh': 8,'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(tmp_path / 'weather_state.json','w'))
		if status is not None:   # the telescope's live status
			(tmp_path / 'status' / 'moa').mkdir(parents=True,exist_ok=True)
			json.dump(dict(status,utc=stamp),open(tmp_path / 'status' / 'moa' / '2026-11-30_moa_status.json','w'))
		return r.step(t.unix)
	return r, reqs, at


def _iso(mjd):
	from astropy.time import Time
	return Time(mjd,format='mjd').isot[:19] + 'Z'


def test_block_observed_out_of_sequence_leaves_the_queue(tmp_path):
	r, (a, b), at = _runner_with_two_targets(tmp_path)
	t = M0 + 0.1
	at(t)
	assert at(t + 30 / 86400)['block']['id'] == a['id']   # the scheduler's pick runs
	for k in (1,2):   # the telescope observes B instead, both exposures good
		write_result(str(tmp_path / 'obs'),'moa',b['id'],k,'good',exptime_s=30,start_utc=_iso(t + (60 + 40 * k) / 86400),
					 end_utc=_iso(t + (90 + 40 * k) / 86400),date='2026-11-30')
	o = at(t + 300 / 86400)
	assert b['id'] not in [q['id'] for q in o['queue']]   # out of the queue
	done = [e for e in o['tonight'] if e['id'] == b['id']]
	assert done and done[0]['status'] == 'done' and done[0]['n_good'] == 2   # and into Completed
	assert not r.loose


def test_current_target_follows_the_telescope(tmp_path):
	r, (a, b), at = _runner_with_two_targets(tmp_path)
	t = M0 + 0.1
	at(t)
	assert at(t + 30 / 86400)['block']['id'] == a['id']
	o = at(t + 60 / 86400,status={'block_id': b['id'],'current_target': b['name'],'status': 'tracking','exposing': True,'shutter': 'open'})
	assert o['block']['id'] == b['id'] and o['telescope']['block_id'] == b['id']   # the current target is what the telescope does
	assert a['id'] not in [e['id'] for e in o['tonight']]   # A was never taken up: not booked
	for k in (1,2):
		write_result(str(tmp_path / 'obs'),'moa',b['id'],k,'good',exptime_s=30,date='2026-11-30')
	o = at(t + 200 / 86400,status={'block_id': None,'status': 'tracking','exposing': False,'shutter': 'open'})
	assert [e['status'] for e in o['tonight'] if e['id'] == b['id']] == ['done'] and b['id'] not in [q['id'] for q in o['queue']]


def test_weather_warnings_off_only_on_the_simulated_stream(tmp_path,monkeypatch):
	from datetime import datetime, timezone
	from astropy.time import Time
	from otehiwai_po.observatory import load_config
	from otehiwai_po import run
	from otehiwai_po.run import Runner
	cfg = load_config('programmes.json')
	cfg['dispatch']['sim_weather_warnings'] = False   # the option off, whatever the deployed setting
	monkeypatch.setattr(run,'load_config',lambda name: cfg if name == 'programmes.json' else load_config(name))
	reqs = [make_request('look','A',[{'filter': 'R','exptime': 60,'count': 2}],2,ra=60.0,dec=-60.0)]
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': reqs,'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	t = Time(M0 + 0.1,format='mjd')
	json.dump({'updated_utc': datetime.fromtimestamp(t.unix,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'),'wind_speed_kmh': 80,'wind_gust_kmh': 95,
			   'humidity_pct': 50,'rain_rate_mm_h': 0,'temperature_c': 4},open(tmp_path / 'weather_state.json','w'))
	out = {}
	for src in ('real','sim'):
		(tmp_path / f'work_{src}').mkdir()
		r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / f'web_{src}'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'),
				   work=str(tmp_path / f'work_{src}'),source=src)
		out[src] = r.step(t.unix)
	assert out['real']['action'] == 'close' and out['real']['weather_warnings'] is True   # the gale closes the real telescope
	assert out['sim']['action'] != 'close' and out['sim']['weather_warnings'] is False    # the simulation keeps observing


def test_reported_exposure_times_share_the_standard_darks(tmp_path):
	from otehiwai_po.run import Runner
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'))
	r.load()
	for k, t in enumerate((30.0019684,30.0026843,29.998,47.0)):
		r.exp_log.append({'block_id': 'calibration:flats-dusk-R','exposure': k + 1,'status': 'good','exptime_s': t})
	assert r.dark_times() == [30.0,47.0]   # shutter timing shares the 30 s darks; a non-standard time keeps its own
	assert r.standard_time(30.0019684) == 30.0 and r.standard_time(47.0) == 47.0



def test_observations_outside_the_schedule_are_recorded(tmp_path):
	from otehiwai_po.run import Runner
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'))
	r.load()
	for bid in ('engineering:J2000 83.82500° -5.39056°','manual:Orion test','fink:LSST 1 (gone from the pool)'):
		write_result(str(tmp_path / 'obs'),'moa',bid,1,'good',exptime_s=30.0019,date='2026-11-30')
	write_result(str(tmp_path / 'obs'),'moa','engineering:J2000 83.82500° -5.39056°',2,'good',exptime_s=30.0021,date='2026-11-30')
	from otehiwai_po.results import append
	append(str(tmp_path / 'obs'),'moa',[{'block_id': 'engineering:pointing-check','exposure': 1,'status': 'good','exptime_s': 10.0,
		'name': 'Orion Nebula','ra_deg': 83.82,'dec_deg': -5.39}],'2026-11-30')
	r.ingest(M0 + 0.1)
	log = {e['id']: e for e in r.dsp.log}
	named = log['engineering:pointing-check']
	assert named['target'] == 'Orion Nebula' and named['name'] == 'Orion Nebula' and named['ra_deg'] == 83.82   # the report's own target and position
	orion = log['engineering:J2000 83.82500° -5.39056°']
	assert orion['status'] == 'done' and orion['n_exp'] == 2 and orion['unscheduled'] and orion['exposures'] == [['R',30.0],['R',30.0]] or orion['exposures'][0][1] == 30.0
	assert log['manual:Orion test']['status'] == 'done' and log['fink:LSST 1 (gone from the pool)']['status'] == 'done'   # every one recorded
	assert r.dsp.used['engineering'] > 60 and r.dsp.used['manual'] > 30
	assert 30.0 in r.dark_times()   # and their darks are taken


def test_moa_slews_on_its_measured_axis_rates():
	t = Telescope('moa')
	assert t.slew_axes_deg_s == {'az': 1.11,'alt': 1.0,'rot': 3.0}
	assert abs(float(t.slew_time(40.0,10.0,50.0,100.0)) - 90 / 1.11) < 1e-6    # azimuth the longer move
	assert abs(float(t.slew_time(30.0,10.0,80.0,20.0)) - 50 / 1.0) < 1e-6      # altitude the longer move
	assert abs(float(t.slew_time(40.0,350.0,40.0,10.0)) - 20 / 1.11) < 1e-6    # the short way round through north
	assert float(t.slew_time(np.nan,np.nan,40.0,10.0)) == 0.0


def test_single_good_exposures_count_as_success(tmp_path):
	from otehiwai_po.run import Runner
	json.dump({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': M0,'requests': [],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	r = Runner('moa',str(tmp_path / 'pool_moa.json'),str(tmp_path),str(tmp_path / 'web'),str(tmp_path / 'h.jsonl'),str(tmp_path / 'obs'))
	r.load()
	r.dsp.log += [{'id': 'look:A','status': 'incomplete','n_exp': 1,'n_good': 1,'exposures': [['R',120.0],['R',120.0],['R',120.0]]},
				  {'id': 'look:B','status': 'aborted','n_exp': 2,'n_good': 0,'exposures': [['R',300.0],['R',300.0]]}]
	assert r.dark_times() == [120.0]   # the one good exposure of an unfinished block needs its darks; a block with none, none

