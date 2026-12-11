import numpy as np
from astropy.time import Time
from astropy.coordinates import SkyCoord, AltAz
import astropy.units as u
from otehiwai_po.observatory import Telescope, NightGrid, night_bounds
from otehiwai_po.request import make_request
from otehiwai_po.conditions import Conditions, SkyMap, weather_open
from otehiwai_po.dispatch import Dispatcher

TEL = Telescope('moa')
M0, M1 = night_bounds(TEL,'2026-11-30')


def req(name,ra,dec,priority=3,too=False,programme='look',**kw):
	return make_request(programme,name,[{'filter': 'R','exptime': 60,'count': 3}],priority,ra=ra,dec=dec,too=too,**kw)


def test_altaz_matches_astropy():
	g = NightGrid(TEL,M0,M0 + 0.1,600)
	ra, dec = np.array([30.0,250.0]), np.array([-60.0,-20.0])
	from otehiwai_po.observatory import precess
	pr, pd = precess(ra,dec,g.mid)
	alt, az = g.altaz(pr,pd)
	t = Time(g.mjd,format='mjd')
	for k in range(2):
		a = SkyCoord(ra[k] * u.deg,dec[k] * u.deg).transform_to(AltAz(obstime=t,location=TEL.location))
		ok = a.alt.deg > 10
		assert np.all(np.abs(alt[k][ok] - a.alt.deg[ok]) < 0.6)  # no refraction or nutation in the fast model


def test_weather_closure():
	assert weather_open({'wind_speed_kmh': 20,'wind_gust_kmh': 25,'humidity_pct': 50,'rain_rate_mm_h': 0},TEL.closure)[0]
	ok, why = weather_open({'wind_speed_kmh': 20,'wind_gust_kmh': 50,'humidity_pct': 50,'rain_rate_mm_h': 0},TEL.closure)
	assert not ok and why == ['wind_gust_kmh 50 > 46']   # MOA gust limit
	ok, why = weather_open({'wind_speed_kmh': 40,'wind_gust_kmh': 45,'humidity_pct': 50,'rain_rate_mm_h': 0},TEL.closure)
	assert not ok and 'wind' in why[0]
	assert not weather_open({'wind_speed_kmh': 20,'wind_gust_kmh': 25,'rain_rate_mm_h': 0},TEL.closure)[0]  # humidity missing


def test_priority_then_interrupt_and_cloud_abort():
	d = Dispatcher(TEL,[req('low',60.0,-60.0,priority=5),req('high',70.0,-55.0,priority=3)],M0,M1)
	t = M0 + 0.2
	first = d.decide(t,Conditions())
	assert first['action'] == 'start' and first['name'] == 'high'
	d.set_requests(d.requests + [req('neo1',80.0,-50.0,priority=0,too=True,programme='neo')])
	cur = dict(first,i=[r['id'] for r in d.requests].index(first['id']))
	moderate_cloud = SkyMap(np.full((64,64),0.75),75.0,0.0)   # ~1.51 mag extinction: moderate cloud -> keep going
	opaque_cloud = SkyMap(np.ones((64,64)),75.0,0.0)          # 100 % opacity (10 mag extinction): completely clouded out -> abort
	# Default production rule (complete_full_block=True): running block finishes before moving on through ToOs and moderate cloud,
	# stops if completely clouded out (>= 3.0 mag) or closed for weather/seismic safety, and queues the ToO next
	assert d.decide(t + 0.001,Conditions(),cur)['action'] == 'continue'
	assert d.decide(t + 0.001,Conditions(sky=moderate_cloud),cur)['action'] == 'continue'
	ab = d.decide(t + 0.001,Conditions(sky=opaque_cloud),cur)
	assert ab['action'] == 'abort' and 'completely clouded out' in ab['reason']
	assert d.decide(t,Conditions(False,['wind']),cur)['action'] == 'close'
	assert d.project(t + 0.001,cur)[0]['name'] == 'neo1'
	# Legacy mid-block preemption remains available when complete_full_block is explicitly disabled
	d_pre = Dispatcher(TEL,d.requests,M0,M1,programmes={'dispatch': {'complete_full_block': False}})
	assert d_pre.decide(t + 0.001,Conditions(),cur)['action'] == 'interrupt'
	assert d_pre.decide(t + 0.001,Conditions(sky=moderate_cloud),cur)['action'] == 'abort'


def test_cloud_steers_to_clear_target():
	# two equal targets; the sky is cloudy to the east only
	g = np.ones((101,101))
	g[:,:50] = 0.0  # columns west of the zenith clear
	d = Dispatcher(TEL,[req('a',60.0,-60.0),req('b',200.0,-60.0)],M0,M1)
	t = M0 + 0.25
	i = d.grid.index(t)
	west = int(np.argmax(np.sin(np.radians(d.az[:,i])) < 0))
	dec = d.decide(t,Conditions(sky=SkyMap(g,75.0,0.0)))
	assert dec['action'] == 'start' and dec['i'] == west


def test_projection_leaves_state():
	d = Dispatcher(TEL,[req(f't{k}',k * 30.0,-50.0) for k in range(12)],M0,M1)
	q = d.project(M0)
	assert len(q) > 3 and not d.done and not d.log
	assert all(b['end_mjd'] <= M1 + 1e-9 for b in q)


def test_standdowns():
	w = {'wind_speed_kmh': 10,'wind_gust_kmh': 15,'humidity_pct': 80,'rain_rate_mm_h': 0}
	sd = {'rain': 1800,'wind': 1800}
	assert not weather_open(w,TEL.closure,{'rain': 600},sd)[0]
	assert weather_open(w,TEL.closure,{'rain': 1900},sd)[0]
	assert weather_open(w,TEL.closure,{'rain': None,'wind': None},sd)[0]
	ok, why = weather_open(w,TEL.closure,{'rain': None,'wind': 300},sd)
	assert not ok and 'wind stand-down' in why[0]
	assert weather_open(w,TEL.closure,{'wind': 1801},sd)[0]


def test_moon_slit_zone():
	from otehiwai_po.observatory import in_slit
	t = Telescope('moa')
	t.moon_slit = {'half_width_deg': 20.0,'min_moon_alt_deg': 0.0,'min_illumination': 0.0}
	# Moon 30 deg up at az 100: slit facing az 100 (in), 115 (cross ~13 deg, in), 140 (cross ~34 deg, out), 280 (behind)
	r = in_slit(t,30.0,100.0,0.9,np.array([100.0,115.0,140.0,280.0]))
	assert r.tolist() == [True,True,False,False]
	assert not in_slit(t,-5.0,100.0,0.9,100.0)
	t.moon_slit = {'half_width_deg': None}
	assert not in_slit(t,30.0,100.0,0.9,100.0)


def test_partial_progress_kept():
	d = Dispatcher(TEL,[req('a',60.0,-60.0)],M0,M1)
	b = d.decide(M0 + 0.2,Conditions())
	d.record(b,M0 + 0.21,2,'aborted',n_good=2)
	b2 = d.decide(M0 + 0.22,Conditions())
	assert len(b2['exposures']) == 1 and not d.done
	d.record(b2,M0 + 0.23,1,'done')
	assert d.done[b2['id']] == 1 and d.decide(M0 + 0.24,Conditions())['action'] == 'idle'


def test_science_altitude_limit():
	d = Dispatcher(TEL,[req('low',0.0,-20.0),req('lowtoo',0.0,-20.0,priority=0,too=True,programme='neo')],M0,M1)
	i = slice(None)
	a = d.alt[0]
	band = (a >= TEL.min_alt_deg) & (a < TEL.science_min_alt_deg) & (d.grid.sun_alt <= TEL.sun_max_alt_deg)
	if band.any():
		assert not d.static[0, band].any() and d.static[1, band].any()


def test_shared_field():
	d = Dispatcher(TEL,[req('a',60.0,-60.0),req('b',60.5,-60.3),req('c',70.0,-60.0)],M0,M1)
	b = d.decide(M0 + 0.2,Conditions())
	assert b['action'] == 'start' and set(b['covers']) | {b['id']} == {'look:a','look:b'}
	d.record(b,M0 + 0.21,3,'done')
	assert d.done.get('look:a') == 1 and d.done.get('look:b') == 1 and 'look:c' not in d.done


def test_cloud_handover_moa_takes_bc_target_under_heavy_cloud():
	from otehiwai_po.exptime import exposures
	from otehiwai_po.allocate import allocate
	pools = {}
	for t, bands in (('moa',['R']),('bc',['g','r','i'])):
		T = Telescope(t)
		m0, m1 = night_bounds(T,'2026-11-30')
		r = make_request('fink','Alert',exposures(T,bands,16.5,10,count=1),1,ra=60.0,dec=-45.0,magnitude=16.5)
		pools[t] = {'telescope': t,'date': '2026-11-30','night_mjd': [m0,m1],'built_mjd': m0,'requests': [r],'errors': {}}
	allocate(pools,handover={'max_priority': 1})
	dm = Dispatcher('moa',pools['moa']['requests'],*pools['moa']['night_mjd'])
	db = Dispatcher('bc',pools['bc']['requests'],*pools['bc']['night_mjd'])
	t = max(dm.grid.mjd[0],db.grid.mjd[0]) + 0.15
	sky = lambda ext: SkyMap(np.full((64,64),1 - 10 ** (-0.4 * ext)),75.0,0.0)
	# clear: the B&C observes it, MOA's standby copy waits
	assert db.candidates(t,Conditions(sky=sky(0.0)))[0][0] and not dm.candidates(t,Conditions(sky=sky(0.0)))[0][0]
	# heavy cloud (1.5 mag, beyond max_extinction_mag and beyond the B&C's S/N): MOA takes it, the B&C leaves it
	assert not db.candidates(t,Conditions(sky=sky(1.5)))[0][0]
	assert dm.candidates(t,Conditions(sky=sky(1.5)))[0][0] and dm.decide(t,Conditions(sky=sky(1.5)))['name'] == 'Alert'
	# cloud too thick for MOA as well: nobody
	assert not dm.candidates(t,Conditions(sky=sky(9.0)))[0][0]


def test_history_refresh_sees_other_telescope_visits(tmp_path):
	from otehiwai_po.history import History
	path = str(tmp_path / 'history.jsonl')
	a, b = History(path), History(path)
	a.add({'kind': 'visit','mjd': 1.0,'programme': 'fink','key': 'fink:X','id': 'x1','name': 'X','n_good': 3,'telescope': 'moa'})
	new = b.refresh(skip_telescope='bc')
	assert [r['id'] for r in new] == ['x1'] and b.refresh(skip_telescope='bc') == []
	assert a.refresh(skip_telescope='moa') == []   # its own record is not taken twice


def test_runner_completes_full_block_before_moving_on(tmp_path):
	import json
	from otehiwai_po.run import Runner
	viewer = tmp_path / 'viewer'
	(viewer / 'history').mkdir(parents=True)
	work = tmp_path / 'work'
	work.mkdir()
	out = tmp_path / 'out'
	t0 = M0 + 0.10
	now_s = float(Time(t0,format='mjd').unix)

	def write_wx(ts):
		iso = Time(ts,format='unix').isot[:19] + 'Z'
		(viewer / 'weather_state.json').write_text(json.dumps({
			'updated_utc': iso,'wind_speed_kmh': 12.0,'wind_gust_kmh': 16.0,'humidity_pct': 45.0,'rain_rate_mm_h': 0.0
		}))

	r_first = req('comet-a',60.0,-55.0,priority=3)
	r_too = req('neo-urgent',70.0,-52.0,priority=0,too=True,programme='neo')
	pool_p = work / 'pool_moa.json'
	pool_p.write_text(json.dumps({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': t0,'requests': [r_first]}))

	write_wx(now_s)
	runner = Runner('moa',str(pool_p),str(viewer),str(out),work=str(work))
	assert runner.step(now_s=now_s)['action'] == 'open_dome'
	s_start = runner.step(now_s=now_s + 30.0)
	assert s_start['action'] == 'start' and s_start['block']['id'] == 'look:comet-a'
	total_block_s = float(s_start['block']['overhead_s'] + s_start['block']['duration_s'])

	# Mid-block (90 s in): a 5-min pool rebuild adds a priority-0 ToO AND drops comet-a from the pool file;
	# comet-a MUST still run to full completion before neo-urgent starts
	pool_p.write_text(json.dumps({'telescope': 'moa','date': '2026-11-30','night_mjd': [M0,M1],'built_mjd': t0 + 0.001,'requests': [r_too]}))
	write_wx(now_s + 90.0)
	s_mid = runner.step(now_s=now_s + 90.0)
	assert s_mid['action'] == 'continue' and s_mid['block']['id'] == 'look:comet-a'
	assert s_mid['queue'][0]['id'] == 'neo:neo-urgent'

	# After the full planned block duration elapses, comet-a books as 'done' (3/3 exposures) and neo-urgent starts next
	t_after = now_s + 30.0 + total_block_s + 5.0
	write_wx(t_after)
	s_next = runner.step(now_s=t_after)
	assert s_next['action'] == 'start' and s_next['block']['id'] == 'neo:neo-urgent'
	assert s_next['tonight'][-1]['id'] == 'look:comet-a' and s_next['tonight'][-1]['status'] == 'done'
	assert s_next['tonight'][-1]['n_exp'] == 3
