from otehiwai_po.observatory import Telescope, night_bounds
from otehiwai_po.request import make_request
from otehiwai_po.exptime import exposures
from otehiwai_po.allocate import allocate

DATE = '2026-11-30'


def pools_for(targets):
	out = {}
	for t, bands in (('moa',['R']),('bc',['g','r','i'])):
		T = Telescope(t)
		m0, m1 = night_bounds(T,DATE)
		reqs = [make_request('look',name,exposures(T,bands,mag,10,count=1),5,ra=ra,dec=dec,magnitude=mag) for name, ra, dec, mag in targets]
		out[t] = {'telescope': t,'date': DATE,'night_mjd': [m0,m1],'built_mjd': m0,'requests': reqs,'errors': {}}
	return out


def test_windshield_raises_the_bc_limit_and_allocation_follows_visibility():
	bc = Telescope('bc')
	assert bc.windshield['state'] == 'up' and bc.min_alt_deg == 40.0
	# two bright targets the B&C reaches S/N on: one high in the south, one that peaks near 36 deg (Dec +10)
	p = allocate(pools_for([('High',60.0,-45.0,15.0),('Low',60.0,10.0,15.0)]))
	where = {r['name']: (t,r['allocation']['reason']) for t, q in p.items() for r in q['requests']}
	assert where['High'][0] == 'bc'
	assert where['Low'][0] == 'moa' and 'bc cannot observe it tonight' in where['Low'][1]
	short = {r['name']: r['allocation']['reason_short'] for q in p.values() for r in q['requests']}
	assert short == {'High': 'bright enough for B&C','Low': 'MOA only'}


def test_source_links():
	from otehiwai_po.links import links
	assert links({'programme': 'neo','name': 'RdSH527 (revisit)'})[1]['url'] == 'https://cneos.jpl.nasa.gov/scout/#/object/RdSH527'
	assert links({'programme': 'fink','name': 'LSST 170046118645727258'})[0]['url'] == 'https://lsst.fink-portal.org/170046118645727258'
	assert 'sstr=C/2022%20E3' in links({'programme': 'look','name': 'C/2022 E3'})[0]['url']
	assert links({'programme': 'inbox','name': 'X'}) == []


def test_fink_stars_left_out_by_class_and_parallax_tns_typed_kept():
	from otehiwai_po.sources.fink import star_reason
	ex = {'cats_classes': [21],'gaia_parallax_snr': 3.0}
	assert star_reason({'f:clf_cats_class': 21},ex) == 'cats 21'
	assert star_reason({'f:clf_cats_class': 11,'f:xm_gaiadr3_Plx': 2.0,'f:xm_gaiadr3_e_Plx': 0.1},ex) == 'gaia parallax'
	assert star_reason({'f:clf_cats_class': 11,'f:xm_gaiadr3_Plx': 0.1,'f:xm_gaiadr3_e_Plx': 0.2},ex) is None
	assert star_reason({'f:clf_cats_class': 21,'f:xm_tns_type': 'SN Ia'},ex) is None
	assert star_reason({'f:clf_cats_class': 'nan'},ex) is None


def test_standard_exposure_times():
	from otehiwai_po.exptime import standard
	L = [1,2,5,10,20,30,60,120,180,300]
	assert standard(13.2,L) == 20 and standard(20,L) == 20 and standard(130,L,hi=300) == 180
	assert standard(130,L,hi=150) == 120   # the next step passes the trailing limit: the one below
	assert standard(0.4,L) == 1 and standard(13.2,None) == 14


def test_cloud_handover_standby_copies():
	# a bright Fink alert (priority 1) and a bright LOOK comet (priority 5), both bright enough for the B&C
	pools = {}
	for t, bands in (('moa',['R']),('bc',['g','r','i'])):
		T = Telescope(t)
		m0, m1 = night_bounds(T,DATE)
		reqs = [make_request(prog,name,exposures(T,bands,15.5,10,count=1),prio,ra=60.0,dec=-45.0,magnitude=15.5)
				for prog, name, prio in (('fink','Alert',1),('look','Comet',5))]
		pools[t] = {'telescope': t,'date': DATE,'night_mjd': [m0,m1],'built_mjd': m0,'requests': reqs,'errors': {}}
	p = allocate(pools,handover={'max_priority': 1,'last_night': True})
	bc = {r['name']: r for r in p['bc']['requests']}
	moa = {r['name']: r for r in p['moa']['requests']}
	assert set(bc) == {'Alert','Comet'} and bc['Alert']['handover'] == 'moa' and 'handover' not in bc['Comet']
	assert set(moa) == {'Alert'} and moa['Alert']['standby']['for'] == 'bc' and moa['Alert']['id'] == bc['Alert']['id']
	assert [e['filter'] for e in moa['Alert']['exposures']] == ['R']
	assert [e['filter'] for e in moa['Alert']['standby']['request']['exposures']] == ['g','r','i']


def test_night_date_changes_at_one_pm_local():
	from datetime import datetime, timezone
	from otehiwai_po.pool import night_date
	# summer (NZDT, UTC+13): 12:59 local is still last night, 13:00 the new one
	assert night_date(datetime(2026,12,8,23,59,tzinfo=timezone.utc)) == '2026-12-08'   # 12:59 NZDT on 12-09
	assert night_date(datetime(2026,12,9,0,0,tzinfo=timezone.utc)) == '2026-12-09'     # 13:00 NZDT
	# winter (NZST, UTC+12): the same local clock time
	assert night_date(datetime(2026,7,9,0,59,tzinfo=timezone.utc)) == '2026-07-08'     # 12:59 NZST
	assert night_date(datetime(2026,7,9,1,0,tzinfo=timezone.utc)) == '2026-07-09'      # 13:00 NZST


def test_moving_target_exposures_within_the_trailing_limit():
	import numpy as np
	from otehiwai_po.observatory import Telescope
	from otehiwai_po.exptime import exposures
	from otehiwai_po.sources.neo import track_rate
	m = np.arange(5) * 10 / 1440   # a track moving 51.3"/min in Dec (C46XY11 on 2026-12-08)
	assert abs(track_rate({'mjd': list(61382.4 + m),'ra': [338.88] * 5,'dec': list(-13.6 - 51.3 / 3600 * np.arange(5) * 10)},61382.41) - 51.3) < 0.01
	assert Telescope('bc').nonsidereal_tracking is True    # the B&C tracks moving targets
	t = Telescope('moa')
	assert t.nonsidereal_tracking is False                 # MOA: to be tested; sidereal with the trailing cap
	assert abs(t.max_trail('R') - 2 * t.detector['bands']['R']['fwhm_arcsec']) < 1e-9   # 2 FWHM
	assert exposures(t,['R'],20.6,5,count=3,rate=9.4)[0]['limit'] is None   # 6M62221's 9.4"/min: 20 s trails under 2 FWHM
	e = exposures(t,['R'],20.6,5,count=3,rate=30.0)[0]   # faster: capped to keep the trail under 2 FWHM
	assert e['exptime'] <= 60 * t.max_trail('R') / 30.0 and e['limit'] == 'trail'
	assert exposures(t,['R'],20.6,5,count=3,rate=51.3)[0]['limit'] == 'min'   # too fast for MOA's 5 s shortest exposure: it trails anyway
	t.nonsidereal_tracking = True
	assert exposures(t,['R'],20.6,5,count=3,rate=51.3)[0]['exptime'] == exposures(t,['R'],20.6,5,count=3)[0]['exptime']   # tracking it: no trailing cap


def test_horizons_command_for_look_names():
	from otehiwai_po.sources.look import horizons_command
	assert horizons_command('6993') == '6993;'
	assert horizons_command('C/2024 T5') == 'DES=C/2024 T5;CAP;NOFRAG;'
	assert horizons_command('29P') == 'DES=29P;CAP;NOFRAG;'
	assert horizons_command('2026 AB1') == 'DES=2026 AB1;'


def test_nonsidereal_tracking_mode_follows_telescope_capability(tmp_path):
	import json
	from otehiwai_po.observatory import Telescope, night_bounds
	from otehiwai_po.sources import look
	from otehiwai_po.run import Runner
	from otehiwai_po.dispatch import Dispatcher

	bc, moa = Telescope('bc'), Telescope('moa')
	m0, m1 = night_bounds(bc,'2026-12-11')
	cfg = {
		'min_mag': 10,'max_mag': 22,'max_dec_deg': 25,'visits_per_night': 1,'snr': 10,
		'filters': ['R'],'telescope_filters': {'moa': ['R'],'bc': ['r']},
		'mag_priority': [],'name_priority': [],'ephemeris': 'none'
	}
	# Slow comet (1.3 "/min, < 2 FWHM in 60 s): B&C still tracks non-sidereally; fast comet (80 "/min): MOA still stays sidereal
	rows = [
		{'Target Name': 'C/2026 SLOW','V Mag.': 16.5,'R.A.': '04 30 00','Dec.': '-25 00 00','Rate ("/min)': 1.3},
		{'Target Name': 'C/2026 FAST','V Mag.': 15.0,'R.A.': '04 35 00','Dec.': '-26 00 00','Rate ("/min)': 80.0}
	]
	reqs_bc = look.requests(bc,cfg,str(tmp_path),table=rows)
	reqs_moa = look.requests(moa,cfg,str(tmp_path),table=rows)
	assert all(r['meta']['needs_nonsidereal'] is True for r in reqs_bc)
	assert all(r['meta']['needs_nonsidereal'] is False for r in reqs_moa)

	# Attach an ephemeris track at Dec = -60 deg (cos Dec = 0.5) moving +0.1000 "/s in coordinate RA (+0.0500 "/s on sky)
	# and -0.1200 "/s in Dec (total sky speed = hypot(0.05, 0.12) = 0.1300 "/s)
	import math
	dt_s = 600.0
	dra_deg = (0.1000 * dt_s) / 3600.0
	ddec_deg = (-0.1200 * dt_s) / 3600.0
	track = {'mjd': [m0,m0 + dt_s / 86400.0],'ra': [67.5,67.5 + dra_deg],'dec': [-60.0,-60.0 + ddec_deg]}
	reqs_bc[0]['track'] = track
	reqs_moa[1]['track'] = track
	p_bc = tmp_path / 'pool_bc.json'
	p_moa = tmp_path / 'pool_moa.json'
	p_bc.write_text(json.dumps({'telescope': 'bc','date': '2026-12-11','night_mjd': [m0,m1],'built_mjd': m0,'requests': reqs_bc}))
	p_moa.write_text(json.dumps({'telescope': 'moa','date': '2026-12-11','night_mjd': [m0,m1],'built_mjd': m0,'requests': reqs_moa}))

	r_bc = Runner('bc',str(p_bc),str(tmp_path),str(tmp_path / 'out'))
	r_bc.dsp = Dispatcher(bc,reqs_bc,m0,m1)
	d_bc = r_bc.describe(0,m0)
	assert d_bc['tracking']['mode'] == 'non-sidereal'
	assert math.isclose(d_bc['rate_ra_arcsec_s'],0.1000,rel_tol=1e-4)          # coordinate dRA/dt (no cos Dec: Teljoy TraRA)
	assert math.isclose(d_bc['rate_ra_cosdec_arcsec_s'],0.0500,rel_tol=1e-3)   # sky dRA/dt * cos(-60 deg)
	assert math.isclose(d_bc['rate_dec_arcsec_s'],-0.1200,rel_tol=1e-4)        # dDec/dt (no cos Dec factor)
	assert math.isclose(d_bc['rate_arcsec_s'],0.1300,rel_tol=1e-3)             # total plane-of-sky speed
	assert math.isclose(d_bc['tracking']['rate_ra_arcsec_s'],0.1000,rel_tol=1e-4)
	assert math.isclose(d_bc['tracking']['rate_dec_arcsec_s'],-0.1200,rel_tol=1e-4)

	r_moa = Runner('moa',str(p_moa),str(tmp_path),str(tmp_path / 'out'))
	r_moa.dsp = Dispatcher(moa,reqs_moa,m0,m1)
	d_moa = r_moa.describe(1,m0)
	assert d_moa['tracking']['mode'] == 'sidereal'
	assert math.isclose(d_moa['tracking']['rate_arcsec_s'],0.1300,rel_tol=1e-3)
