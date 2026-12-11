import copy
import numpy as np
from otehiwai_po.observatory import Telescope, night_bounds, load_config
from otehiwai_po.request import make_request
from otehiwai_po.conditions import Conditions
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.history import History, target_key

TEL = Telescope('moa')
M0, M1 = night_bounds(TEL,'2026-11-30')


def req(name,ra,dec,programme,priority=5,**kw):
	return make_request(programme,name,[{'filter': 'R','exptime': 60,'count': 3}],priority,ra=ra,dec=dec,**kw)


def cfg(**prog):
	c = copy.deepcopy(load_config('programmes.json'))
	for p, v in prog.items():
		c['programmes'].setdefault(p,{}).update(v)
	return c


def test_overdue_cadence_target_wins_within_tier():
	# two equal targets of the same programme and tier; one was observed last night, the other four nights ago
	c = cfg(lsst_shadow={'target_cadence_days': 1.0})
	a, b = req('A',60.0,-60.0,'lsst_shadow'), req('B',61.0,-60.0,'lsst_shadow')
	h = History(records=[{'mjd': M0 - 1.0,'programme': 'lsst_shadow','key': target_key(a),'open_s': 180},
						 {'mjd': M0 - 4.0,'programme': 'lsst_shadow','key': target_key(b),'open_s': 180}])
	d = Dispatcher(TEL,[a,b],M0,M1,c,history=h)
	share, weight, cadw = d.programme_weights(M0 + 0.2)
	assert cadw[0] >= 1.0 and cadw[1] == c['dispatch']['cadence_max']
	assert d.decide(M0 + 0.2,Conditions())['name'] == 'B'


def test_never_observed_gets_cadence_max_and_no_target_is_neutral():
	c = cfg(lsst_shadow={'target_cadence_days': 1.0})
	d = Dispatcher(TEL,[req('A',60.0,-60.0,'lsst_shadow'),req('C',62.0,-60.0,'look')],M0,M1,c,history=History())
	_, _, cadw = d.programme_weights(M0 + 0.2)
	assert cadw[0] == c['dispatch']['cadence_max'] and cadw[1] == 1.0


def test_share_from_history_raises_the_underserved_programme():
	c = cfg(look={'share': 0.5},fink={'share': 0.5})
	h = History(records=[{'kind': 'block','mjd': M0 - 2.0,'programme': 'look','key': 'look:x','open_s': 9000.0},
						 {'kind': 'block','mjd': M0 - 2.0,'programme': 'fink','key': 'fink:y','open_s': 1000.0}])
	d = Dispatcher(TEL,[req('L',60.0,-60.0,'look'),req('F',61.0,-60.0,'fink')],M0,M1,c,history=h)
	share, _, _ = d.programme_weights(M0 + 0.2)
	assert share[1] > 1.0 > share[0]
	lo, hi = c['dispatch']['share_clip']
	assert lo <= share.min() and share.max() <= hi


def test_completed_visit_is_logged_but_projection_is_not(tmp_path):
	h = History(str(tmp_path / 'visits.jsonl'))
	d = Dispatcher(TEL,[req('A',60.0,-60.0,'look'),req('B',70.0,-55.0,'look')],M0,M1,history=h)
	d.project(M0 + 0.1)
	assert len(h.records) == 0
	dec = d.decide(M0 + 0.1,Conditions())
	d.record(dec,M0 + 0.11,len(dec['exposures']),'done')
	assert [r['kind'] for r in h.records] == ['block','visit'] and h.records[1]['key'] == target_key(d.requests[dec['i']])
	assert len(History(str(tmp_path / 'visits.jsonl')).records) == 2   # persisted for the next night


def test_priority_is_a_weight_so_an_overdue_underserved_target_can_win():
	# LSST shadow (priority 9) against Fink (priority 1): Fink wins when both are on schedule; an LSST field
	# never observed (cadence weight 3) in a programme far below its share (share weight 4) outranks it
	c = cfg(lsst_shadow={'target_cadence_days': 1.0,'share': 0.5},fink={'share': 0.5})
	s = req('S',60.0,-60.0,'lsst_shadow',priority=9)
	f = req('F',61.0,-60.0,'fink',priority=1)
	on_time = History(records=[{'mjd': M0 - 0.9,'programme': 'lsst_shadow','key': target_key(s),'open_s': 1000.0},
							   {'kind': 'block','mjd': M0 - 0.9,'programme': 'fink','key': 'fink:z','open_s': 1000.0}])
	assert Dispatcher(TEL,[s,f],M0,M1,c,history=on_time).decide(M0 + 0.2,Conditions())['name'] == 'F'
	behind = History(records=[{'kind': 'block','mjd': M0 - 2.0,'programme': 'fink','key': 'fink:z','open_s': 20000.0}])
	assert Dispatcher(TEL,[s,f],M0,M1,c,history=behind).decide(M0 + 0.2,Conditions())['name'] == 'S'


def test_target_of_opportunity_still_first():
	d = Dispatcher(TEL,[req('F',61.0,-60.0,'fink',priority=1),req('N',62.0,-60.0,'neo',priority=0,too=True)],M0,M1)
	assert d.decide(M0 + 0.2,Conditions())['name'] == 'N'


def test_window_tonight_only_outranks_a_long_window_and_named_nights_limit_visibility():
	from otehiwai_po.history import History
	a = req('Tonight',60.0,-60.0,'look',priority=5,windows=[[M0,M1]])
	b = req('Week',61.0,-60.0,'look',priority=5,windows=[[M0,M1 + 7.0]])
	d = Dispatcher(TEL,[a,b],M0,M1)
	ww = d.window_weights()
	assert ww[0] == d.cfg['dispatch']['window_max'] and ww[1] == 1.0
	assert d.decide(M0 + 0.2,Conditions())['name'] == 'Tonight'
	# a request for another night is not observable tonight; ISO windows are accepted
	c = req('Later',62.0,-60.0,'look',priority=5,nights=['2026-12-05'])
	e = req('Iso',63.0,-60.0,'look',priority=5,windows=[['2020-01-01T00:00:00','2020-01-02T00:00:00']])
	d2 = Dispatcher(TEL,[c,e],M0,M1)
	assert d2.decide(M0 + 0.2,Conditions())['action'] == 'idle'


def test_last_night_target_first_when_clear_else_merit():
	# an LSST field on the last night of its window (priority 9) against a Fink alert (priority 1): the last-night
	# field is chosen while its sky is clear; with cloud on it the Fink alert is chosen
	s = req('S',60.0,-60.0,'lsst_shadow',priority=9,windows=[[M0,M1]])
	f = req('F',61.0,-60.0,'fink',priority=1)
	d = Dispatcher(TEL,[s,f],M0,M1)
	assert list(d.later_nights()[:1]) == [0.0] and np.isnan(d.later_nights()[1])
	assert d.decide(M0 + 0.2,Conditions())['name'] == 'S'

	class Cloud(Conditions):
		def opacity(self,alt,az):
			o = np.zeros(len(alt))
			o[[r['name'] for r in d.requests].index('S')] = 0.9
			return o
	assert d.decide(M0 + 0.2,Cloud())['name'] == 'F'
	# a window reaching tomorrow is weighted, not put first
	s2 = req('S2',60.0,-60.0,'lsst_shadow',priority=9,windows=[[M0,M1 + 1.0]])
	assert Dispatcher(TEL,[s2,f],M0,M1).decide(M0 + 0.2,Conditions())['name'] == 'F'
	# a target of opportunity still comes before the last-night target
	n = req('N',62.0,-60.0,'neo',priority=0,too=True)
	assert Dispatcher(TEL,[s,f,n],M0,M1).decide(M0 + 0.2,Conditions())['name'] == 'N'


def test_ledger_counts_good_exposure_time_including_partial_visits():
	h = History()
	a = req('A',60.0,-60.0,'look')
	d = Dispatcher(TEL,[a],M0,M1,history=h)
	dec = d.decide(M0 + 0.1,Conditions())
	n = len(dec['exposures'])
	t = sum(e[1] for e in dec['exposures'])
	d.record(dec,M0 + 0.11,n,'aborted',n_good=n - 1)   # one exposure lost to cloud: no visit, but the good time counts
	assert [r['kind'] for r in h.records] == ['block']
	u = h.time_used()['look']
	assert np.isclose(u['open_s'],t * (n - 1) / n) and u['visits'] == 0 and u['good_exposures'] == n - 1
	assert np.isclose(u['elapsed_s'],0.01 * 86400.0)
	assert np.isclose(d.used['look'],u['open_s'])


def test_time_limit_stops_a_programme_when_its_allocation_runs_out():
	f = req('F',61.0,-60.0,'fink',priority=1)
	look = req('L',85.0,-60.0,'look',priority=5)   # outside Fink's field
	block_s = 3 * 60.0
	spent = [{'kind': 'block','mjd': M0 - 3.0,'programme': 'fink','key': 'fink:x','open_s': 3600.0}]
	# 1 h allocation since before the spent block: used up, so Fink is never chosen
	c = cfg(fink={'time_limit_h': 1.0,'time_limit_start': M0 - 10.0})
	d = Dispatcher(TEL,[f,look],M0,M1,c,history=History(records=spent))
	assert d.decide(M0 + 0.2,Conditions())['name'] == 'L'
	# a new allocation period starting after that block: Fink is chosen again
	c = cfg(fink={'time_limit_h': 1.0,'time_limit_start': M0 - 1.0})
	assert Dispatcher(TEL,[f,look],M0,M1,c,history=History(records=spent)).decide(M0 + 0.2,Conditions())['name'] == 'F'
	# less left than one block's open-shutter time: not started
	c = cfg(fink={'time_limit_h': (block_s - 1) / 3600.0})
	assert Dispatcher(TEL,[f,look],M0,M1,c,history=History()).decide(M0 + 0.2,Conditions())['name'] == 'L'
	# time used tonight counts against the limit
	c = cfg(fink={'time_limit_h': (block_s + 1) / 3600.0})
	d = Dispatcher(TEL,[f,req('F2',110.0,-60.0,'fink',priority=1),look],M0,M1,c,history=History())
	dec = d.decide(M0 + 0.2,Conditions())
	assert dec['programme'] == 'fink'
	d.record(dec,M0 + 0.21,len(dec['exposures']),'done')
	assert d.decide(M0 + 0.22,Conditions())['name'] == 'L'


def test_thin_cloud_allowed_with_longer_exposures_thick_cloud_not():
	r = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 3}],5,ra=60.0,dec=-60.0)
	d = Dispatcher(TEL,[r],M0,M1)
	assert d.max_ext == d.cfg['dispatch']['max_extinction_mag']

	def sky(opacity):
		class C(Conditions):
			def opacity(self,alt,az):
				return np.full(len(alt),opacity)
		return C()
	thin = d.decide(M0 + 0.2,sky(0.4))   # 0.55 mag: under the limit
	assert thin['action'] == 'start' and abs(thin['cloud_ext_mag'] - 0.555) < 0.01
	f = 10 ** (0.8 * thin['cloud_ext_mag'])
	from otehiwai_po.exptime import standard
	assert [t for _, t in thin['exposures']] == [standard(60 * f,TEL.standard_exptimes_s,300)] * 3 == [180.0] * 3   # 167 s needed
	assert d.decide(M0 + 0.2,sky(0.6))['action'] == 'idle'   # 0.99 mag: over the start limit (won't start a new block)
	cur = dict(thin)
	assert d.decide(M0 + 0.21,sky(0.6),current=cur)['action'] == 'continue'    # 0.99 mag moderate cloud: keep going
	assert d.decide(M0 + 0.21,sky(0.4),current=cur)['action'] == 'continue'
	assert d.decide(M0 + 0.21,sky(0.95),current=cur)['action'] == 'abort'      # 3.25 mag (>= 3.0 mag): completely clouded out -> stop
	d_abort = Dispatcher(TEL,[r],M0,M1,programmes={'dispatch': {'max_extinction_mag': 0.75,'complete_full_block': False}})
	assert d_abort.decide(M0 + 0.21,sky(0.6),current=cur)['action'] == 'abort'


def test_cloud_exposures_from_the_calculator_keep_the_snr():
	from otehiwai_po.exptime import exposures
	ex = exposures(TEL,['R'],19.0,10,count=2)                 # clear-sky plan from the MOA detector model
	r = make_request('look','B',ex,5,ra=60.0,dec=-60.0,magnitude=19.0)
	d = Dispatcher(TEL,[r],M0,M1)
	cp = d.cloud_plan(0,0.5)['R']                              # half a magnitude of cloud
	assert cp['basis'] == 'calculator' and cp['exptime'] > ex[0]['exptime'] and cp['snr'] >= 10 - 1e-6
	f = cp['exptime'] / ex[0]['exptime']
	assert 10 ** (0.4 * 0.5) - 0.05 <= f <= 10 ** (0.8 * 0.5) + 0.05   # between the source- and sky-limited cases
	assert d.cloud_plan(0,0.0)['R']['exptime'] == ex[0]['exptime']


def test_standdown_counts_as_its_reason_in_priority_order():
	from otehiwai_po.conditions import weather_open
	lim = {'wind_speed_kmh': 40,'wind_gust_kmh': 50,'humidity_pct': 95,'rain': True}
	calm = {'wind_speed_kmh': 10,'wind_gust_kmh': 15,'humidity_pct': 99,'rain_rate_mm_h': 0}
	ok, r = weather_open(calm,lim,since={'rain': 600,'wind': 60},standdown={'rain': 1800,'wind': 300})
	assert not ok and [x.split()[0] for x in r] == ['rain','wind','humidity_pct']   # both stand-downs listed with humidity over
	ok, r = weather_open(dict(calm,humidity_pct=50,wind_speed_kmh=60),lim,since={'rain': 600,'wind': 0},standdown={'rain': 1800,'wind': 300})
	assert r[0].startswith('rain stand-down') and r[1].startswith('wind_speed_kmh 60')
	assert weather_open(dict(calm,humidity_pct=50),lim,since={'rain': 2000,'wind': 400},standdown={'rain': 1800,'wind': 300}) == (True,[])


def test_closures_from_the_decision_log(tmp_path):
	import json
	from otehiwai_po.run import closures
	p = tmp_path / 'log.jsonl'
	rows = [('10:00','idle',None),('10:01','close',['wind_speed_kmh 50 > 36']),('10:02','close',['rain 1.00 mm/h','wind_gust_kmh 60 > 46']),
			('10:03','start',None),('10:04','close',['wind stand-down (2 of 10 min since the wind fell under the limit)'])]
	p.write_text('\n'.join(json.dumps({'utc': f'2026-12-08T{t}:00Z','action': a,'reason': r}) for t, a, r in rows) + '\n')
	c = closures(str(p))
	assert [(x['start_utc'][11:16],x['end_utc'][11:16],x['reasons'],x['ongoing']) for x in c] == \
		[('10:01','10:03',['rain','wind'],False),('10:04','10:04',['wind'],True)]


def test_cloud_idle_counts_as_weather():
	import json
	from otehiwai_po.run import closures
	import tempfile, os
	rows = [('10:00','close',['wind_speed_kmh 50 > 36']),('10:01','idle','cloud over every observable target'),('10:02','abort','cloud on target (0.9 mag extinction)'),
			('10:03','idle',None),('10:04','idle','cloud over every observable target')]
	with tempfile.TemporaryDirectory() as d:
		p = os.path.join(d,'log.jsonl')
		open(p,'w').write('\n'.join(json.dumps({'utc': f'2026-12-08T{t}:00Z','action': a,'reason': r}) for t, a, r in rows) + '\n')
		c = closures(p)
	assert [(x['start_utc'][11:16],x['end_utc'][11:16],x['reasons'],x['ongoing']) for x in c] == \
		[('10:00','10:03',['wind','cloud'],False),('10:04','10:04',['cloud'],True)]


def test_idle_under_cloud_gives_the_reason():
	r = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 1}],5,ra=60.0,dec=-60.0)
	d = Dispatcher(TEL,[r],M0,M1)

	class C(Conditions):
		def opacity(self,alt,az):
			return np.full(np.shape(alt),0.9)

		def clear_minutes(self,alt,az):
			return np.full(np.shape(alt),np.nan)
	cloudy = C(True,[],sky=object())
	assert d.decide(M0 + 0.2,cloudy) == {'action': 'idle','reason': 'cloud over every observable target'}
	assert d.decide(M0 + 0.2,Conditions()).get('action') == 'start'
