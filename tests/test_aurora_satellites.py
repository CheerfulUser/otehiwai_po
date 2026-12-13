import math
import numpy as np
from astropy.coordinates import SkyCoord, AltAz, FK5
from astropy.time import Time
import astropy.units as u
from otehiwai_po.observatory import Telescope, night_bounds, precess
from otehiwai_po.request import make_request
from otehiwai_po.conditions import Conditions
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.exptime import snr as point_snr
from otehiwai_po.satellites import SatelliteCatalog, streak_snr, check_block_satellites, DAY
from otehiwai_po.sources import satellites as sat_source

MOA = Telescope('moa')
BC = Telescope('bc')
M0, M1 = night_bounds(MOA,'2026-12-11')


def _circular_omm(norad_id,name,inc_deg,raan_deg,ma_deg,mean_motion_rev_day,epoch_iso,std_mag):
	return {
		'OBJECT_NAME': name,
		'OBJECT_ID': f'2026-{norad_id:03d}A',
		'NORAD_CAT_ID': int(norad_id),
		'EPOCH': epoch_iso,
		'MEAN_MOTION': float(mean_motion_rev_day),
		'ECCENTRICITY': 0.0001,
		'INCLINATION': float(inc_deg),
		'RA_OF_ASC_NODE': float(raan_deg),
		'ARG_OF_PERICENTER': 0.0,
		'MEAN_ANOMALY': float(ma_deg),
		'EPHEMERIS_TYPE': 0,
		'CLASSIFICATION_TYPE': 'U',
		'ELEMENT_SET_NO': 999,
		'REV_AT_EPOCH': 100,
		'BSTAR': 0.0,
		'MEAN_MOTION_DOT': 0.0,
		'MEAN_MOTION_DDOT': 0.0,
		'category': 'starlink' if std_mag > 3 else 'station',
		'std_mag_1000km': float(std_mag)
	}


def _find_sunlit_overhead_satellite(tel,mjd_ref,mean_motion=15.0,std_mag=6.0,norad_id=90001,name='TESTSAT-1'):
	"""Build a synthetic satellite that is sunlit and high above Mt John at mjd_ref, and return (catalog, j2000_ra, j2000_dec)."""
	epoch_iso = Time(mjd_ref,format='mjd').isot[:19]
	rows = []
	nid = norad_id
	for raan in range(0,360,10):
		for ma in range(200,345,4):
			rows.append(_circular_omm(nid,name,65.0,raan,ma,mean_motion,epoch_iso,std_mag))
			nid += 1
	cat = SatelliteCatalog(rows)
	if len(cat) == 0:
		from otehiwai_po.satellites import _row_to_satrec
		_row_to_satrec(rows[0])
	assert len(cat) == len(rows)
	p = cat.propagate_topocentric(tel,[mjd_ref])
	good = np.where(p['ok'][:,0] & (p['f_sun'][:,0] > 0.9) & (p['alt_deg'][:,0] > 45.0))[0]
	assert len(good) > 0
	pick = int(good[np.argmax(p['alt_deg'][good,0])])
	chosen = dict(rows[pick],NORAD_CAT_ID=norad_id,OBJECT_NAME=name)
	sub = SatelliteCatalog([chosen])
	ps = sub.propagate_topocentric(tel,[mjd_ref])
	# Convert equinox-of-date TEME position back to ICRS J2000 so request coordinates match Dispatcher precession
	t_eq = Time(mjd_ref,format='mjd')
	icrs = SkyCoord(ps['ra_deg'][0,0] * u.deg,ps['dec_deg'][0,0] * u.deg,frame=FK5(equinox=t_eq)).icrs
	return sub, float(icrs.ra.deg), float(icrs.dec.deg)


def test_streak_snr_stationary_identity_and_velocity_scaling():
	det = MOA.detector
	s0, eff0, dwell0 = streak_snr(17.5,60.0,0.0,'R',det,airmass=1.2)
	ref = point_snr(17.5,60.0,'R',det,airmass=1.2)
	assert math.isclose(float(s0),float(ref),rel_tol=1e-10)
	assert math.isclose(float(dwell0),60.0,rel_tol=1e-10)

	# Fast faint LEO (V_above ~ 8.0, 1800 "/s = 0.5 deg/s): dwell ~ 1.2 ms -> low streak S/N (< 50 avoid threshold),
	# whereas the same V_above = 8.0 moving slowly (20 "/s) exceeds the avoid threshold (>= 50)
	s_fast_faint, eff_fast_faint, dwell_fast = streak_snr(8.0,60.0,1800.0,'R',det,airmass=1.2)
	assert float(dwell_fast) < 0.005
	assert float(s_fast_faint) < 50.0
	assert float(eff_fast_faint) > 19.0
	s_slow_same_mag, _, _ = streak_snr(8.0,60.0,20.0,'R',det,airmass=1.2)
	assert float(s_slow_same_mag) >= 50.0

	# Bright LEO (V_above ~ 1.5, 1800 "/s): high streak S/N -> triggers avoidance (>= 50)
	s_fast_bright, _, _ = streak_snr(1.5,60.0,1800.0,'R',det,airmass=1.2)
	assert float(s_fast_bright) >= 50.0


def test_faint_satellite_streak_allowed_and_flagged_with_info():
	# Evening twilight / early night when LEO satellites at ~550 km are sunlit
	t_start = M0 + 0.03
	# Estimate overhead_s first on a dummy request, then place the faint LEO crossing at shutter_open + 8 s
	cat_probe, ra0, dec0 = _find_sunlit_overhead_satellite(MOA,t_start + 30.0 / DAY,mean_motion=15.1,std_mag=8.5,
														   norad_id=91001,name='FAINT-LEO')
	r1 = make_request('look','field-a',[{'filter': 'R','exptime': 60,'count': 2}],3,ra=ra0,dec=dec0)
	d_probe = Dispatcher(MOA,[r1],M0,M1)
	b_probe = d_probe.decide(t_start,Conditions())
	assert b_probe['action'] == 'start'
	t_cross = t_start + (b_probe['overhead_s'] + 8.0) / DAY

	cat, ra_c, dec_c = _find_sunlit_overhead_satellite(MOA,t_cross,mean_motion=15.1,std_mag=8.5,
													   norad_id=91001,name='FAINT-LEO')
	req_target = make_request('look','field-faint',[{'filter': 'R','exptime': 60,'count': 2}],3,ra=ra_c,dec=dec_c)
	d = Dispatcher(MOA,[req_target],M0,M1,sat_catalog=cat)
	dec = d.decide(t_start,Conditions())
	assert dec['action'] == 'start'
	assert dec['satellite_hold_s'] == 0.0
	assert dec['possible_satellite_contamination'] is True
	assert len(dec['satellite_crossings']) >= 1
	c0 = dec['satellite_crossings'][0]
	assert c0['norad_id'] == 91001 and c0['name'] == 'FAINT-LEO'
	assert c0['streak_snr'] < 50.0 and c0['severity'] == 'flag'
	assert c0['exposure'] == 1
	assert len(c0['tle_line1']) == 69 and c0['tle_line1'].startswith('1 ')
	assert len(c0['tle_line2']) == 69 and c0['tle_line2'].startswith('2 ')
	assert c0['tle'] == ['FAINT-LEO',c0['tle_line1'],c0['tle_line2']]
	assert c0['tle_epoch_utc'].endswith('Z')
	from sgp4.api import Satrec
	parsed_tle = Satrec.twoline2rv(c0['tle_line1'],c0['tle_line2'])
	assert parsed_tle.error == 0 and parsed_tle.satnum == 91001

	# Booking the block records contamination and satellite metadata (including TLE) in both tonight's log and History
	d.record(dec,t_start + 150.0 / DAY,2,'done')
	assert d.log[-1]['possible_satellite_contamination'] is True
	assert d.log[-1]['satellite_crossings'][0]['norad_id'] == 91001
	assert d.log[-1]['satellite_crossings'][0]['tle_line1'] == c0['tle_line1']
	blocks = [x for x in d.history.records if x.get('kind') == 'block']
	assert len(blocks) == 1 and blocks[0]['possible_satellite_contamination'] is True
	assert blocks[0]['satellite_crossings'][0]['name'] == 'FAINT-LEO'
	assert blocks[0]['satellite_crossings'][0]['tle_line2'] == c0['tle_line2']


def test_bright_satellite_shutter_hold_and_slow_bright_avoidance():
	t_start = M0 + 0.03
	# 1. Fast bright station crossing 2 s after shutter open -> short shutter hold clears exposure 1
	cat_p, ra0, dec0 = _find_sunlit_overhead_satellite(BC,t_start + 20.0 / DAY,mean_motion=15.4,std_mag=-1.5,
													   norad_id=25544,name='ISS (ZARYA)')
	r_p = make_request('fink','sn-bright-sat',[{'filter': 'r','exptime': 30,'count': 1}],1,ra=ra0,dec=dec0)
	b_p = Dispatcher(BC,[r_p],M0,M1).decide(t_start,Conditions())
	assert b_p['action'] == 'start'
	t_hit = t_start + (b_p['overhead_s'] + 2.0) / DAY
	cat_fast, ra_f, dec_f = _find_sunlit_overhead_satellite(BC,t_hit,mean_motion=15.4,std_mag=-1.5,
															norad_id=25544,name='ISS (ZARYA)')
	r_fast = make_request('fink','sn-bright-sat',[{'filter': 'r','exptime': 30,'count': 1}],1,ra=ra_f,dec=dec_f)
	d_fast = Dispatcher(BC,[r_fast],M0,M1,sat_catalog=cat_fast)
	dec_fast = d_fast.decide(t_start,Conditions())
	assert dec_fast['action'] == 'start'
	assert 1.0 <= dec_fast['satellite_hold_s'] <= 25.0
	assert len(dec_fast['satellite_avoided']) == 1 and dec_fast['satellite_avoided'][0]['norad_id'] == 25544
	assert dec_fast['possible_satellite_contamination'] is False

	# 2. Very slow bright high-orbit satellite lingering across the field (> 60 s in FoV) -> blocks candidate 1, picks candidate 2
	cat_slow, ra_s, dec_s = _find_sunlit_overhead_satellite(MOA,t_start + 35.0 / DAY,mean_motion=1.05,std_mag=-3.5,
															norad_id=92002,name='BRIGHT-GEO')
	# Confirm check_block_satellites marks it blocked
	chk = check_block_satellites(cat_slow,MOA,ra_s,dec_s,t_start + 20.0 / DAY,[('R',120.0)],max_hold_s=25.0)
	assert chk['blocked'] is True
	r_blocked = make_request('fink','blocked-field',[{'filter': 'R','exptime': 120,'count': 1}],1,ra=ra_s,dec=dec_s)
	# Place backup target 30 deg away in RA
	r_clean = make_request('fink','clean-field',[{'filter': 'R','exptime': 120,'count': 1}],2,ra=(ra_s + 35.0) % 360.0,dec=dec_s)
	d_avoid = Dispatcher(MOA,[r_blocked,r_clean],M0,M1,sat_catalog=cat_slow)
	dec_avoid = d_avoid.decide(t_start,Conditions())
	assert dec_avoid['action'] == 'start' and dec_avoid['name'] == 'clean-field'


def test_satellite_targeting_ambush_and_nonsidereal():
	t_pass = M0 + 0.04
	cat_leo, _, _ = _find_sunlit_overhead_satellite(MOA,t_pass,mean_motion=15.2,std_mag=1.0,norad_id=25544,name='ISS (ZARYA)')
	cfg_leo = {'targets': [25544],'priority': 1,'filters': ['R'],'telescope_filters': {'moa': ['R'],'bc': ['r']}}
	reqs_moa = sat_source.requests(MOA,cfg_leo,None,M0,M1,now_mjd=M0,catalog=cat_leo)
	assert len(reqs_moa) >= 1
	assert reqs_moa[0]['meta']['tracking_strategy'] == 'sidereal_ambush'
	assert reqs_moa[0]['meta']['norad_id'] == 25544

	# Targeted satellite must never avoid itself during its own ambush window
	w0, w1 = reqs_moa[0]['windows'][0]
	d_amb = Dispatcher(MOA,reqs_moa,M0,M1,sat_catalog=cat_leo)
	dec_amb = d_amb.decide(0.5 * (w0 + w1),Conditions())
	assert dec_amb['action'] == 'start' and dec_amb['satellite_hold_s'] == 0.0

	# Slow high-orbit satellite on B&C uses non-sidereal tracking
	cat_heo, _, _ = _find_sunlit_overhead_satellite(BC,t_pass,mean_motion=1.5,std_mag=11.0,norad_id=93001,name='HIGH-SAT')
	cfg_heo = {'targets': [93001],'priority': 2,'filters': ['r'],'max_nonsidereal_rate_arcsec_min': 3600.0,'snr': 10,'count': 2}
	reqs_bc = sat_source.requests(BC,cfg_heo,None,M0,M1,now_mjd=M0,catalog=cat_heo)
	assert len(reqs_bc) >= 1
	assert reqs_bc[0]['meta']['tracking_strategy'] == 'nonsidereal'
	assert 'track' in reqs_bc[0]


def test_aurora_southern_avoidance_and_too_exemption():
	t_obs = M0 + 0.15
	t_ast = Time(t_obs,format='mjd')
	# Build one target due south at alt 32 deg (az 180 deg) and one due north at alt 42 deg (az 0 deg)
	c_south = SkyCoord(alt=32.0 * u.deg,az=180.0 * u.deg,frame=AltAz(obstime=t_ast,location=MOA.location)).icrs
	c_north = SkyCoord(alt=42.0 * u.deg,az=0.0 * u.deg,frame=AltAz(obstime=t_ast,location=MOA.location)).icrs
	r_south = make_request('fink','south-sn',[{'filter': 'R','exptime': 60,'count': 2}],1,ra=c_south.ra.deg,dec=c_south.dec.deg)
	r_north = make_request('look','north-comet',[{'filter': 'R','exptime': 60,'count': 2}],4,ra=c_north.ra.deg,dec=c_north.dec.deg)

	d = Dispatcher(MOA,[r_south,r_north],M0,M1)
	# Quiet geomagnetic state: higher-priority southern target starts
	quiet = Conditions()
	b0 = d.decide(t_obs,quiet)
	assert b0['action'] == 'start' and b0['name'] == 'south-sn'
	assert b0['possible_aurora_illumination'] is False
	assert b0['aurora_illumination'] is None

	# Aurora becomes active: running non-ToO southern block is aborted, and next decision steers north
	aurora_on = {
		'updated_utc': t_ast.isot[:19] + 'Z',
		'active': True,
		'level': 'storm',
		'intensity': 0.78,
		'avoid_zone': {'enabled': True,'az_min_deg': 120.0,'az_max_deg': 240.0,'max_alt_deg': 45.0,'allow_too': True},
		'noaa': {'kp': 6.67,'hemi_power_south_gw': 115.0,'ovation_horizon_max': 72.0},
		'camera': {'score_sigma': 12.4,'red_excess': 0.21,'green_excess': 0.08}
	}
	cond_aur = Conditions(aurora=aurora_on)
	# Default production rule (complete_full_block=True): running block finishes first, then next block steers north
	assert d.decide(t_obs + 60.0 / DAY,cond_aur,current=b0)['action'] == 'continue'
	d_pre = Dispatcher(MOA,[r_south,r_north],M0,M1,programmes={'dispatch': {'complete_full_block': False}})
	ab = d_pre.decide(t_obs + 60.0 / DAY,cond_aur,current=b0)
	assert ab['action'] == 'abort' and ab['reason'].startswith('aurora in southern sky')

	b_next = d.decide(t_obs + 60.0 / DAY,cond_aur)
	assert b_next['action'] == 'start' and b_next['name'] == 'north-comet'
	assert b_next['possible_aurora_illumination'] is True
	assert b_next['aurora_illumination']['regime'] == 'all_sky_geomagnetic_storm_glow'
	assert b_next['aurora_illumination']['kp'] == 6.67

	# When only the southern non-ToO target is available, dispatcher idles with aurora reason
	d_only_s = Dispatcher(MOA,[r_south],M0,M1)
	idle_s = d_only_s.decide(t_obs,cond_aur)
	assert idle_s['action'] == 'idle' and 'aurora' in idle_s.get('reason','')

	# Priority-0 ToO in the southern zone is exempted when allow_too is True, and explicitly flagged for aurora illumination
	r_too_s = make_request('neo','south-neo',[{'filter': 'R','exptime': 30,'count': 2}],0,
						   ra=c_south.ra.deg,dec=c_south.dec.deg,too=True)
	d_too = Dispatcher(MOA,[r_too_s],M0,M1)
	dec_too = d_too.decide(t_obs,cond_aur)
	assert dec_too['action'] == 'start' and dec_too['name'] == 'south-neo'
	assert dec_too['possible_aurora_illumination'] is True
	assert dec_too['aurora_illumination']['regime'] == 'inside_southern_avoidance_zone'


def test_runner_live_aurora_and_exposure_contamination(tmp_path):
	import json
	from otehiwai_po.run import Runner
	from otehiwai_po.results import write_result, obs_path

	viewer = tmp_path / 'viewer'
	(viewer / 'satellites').mkdir(parents=True)
	(viewer / 'history').mkdir(parents=True)
	work = tmp_path / 'work'
	work.mkdir()
	out = tmp_path / 'out'

	t_step = M0 + 0.03
	now_s = float(Time(t_step,format='mjd').unix)
	iso_now = Time(t_step,format='mjd').isot[:19] + 'Z'

	# Faint LEO crossing exposure 1 (~8 s after dome open + slew)
	# Step 1 opens the dome, Step 2 starts the block; estimate slew overhead first
	cat_p, ra0, dec0 = _find_sunlit_overhead_satellite(MOA,t_step + 60.0 / DAY,mean_motion=15.1,std_mag=8.5,
													   norad_id=94001,name='RUNNER-LEO')
	r0 = make_request('look','runner-field',[{'filter': 'R','exptime': 60,'count': 2}],3,ra=ra0,dec=dec0)
	b0 = Dispatcher(MOA,[r0],M0,M1).decide(t_step + 30.0 / DAY,Conditions())
	t_hit = t_step + (30.0 + b0['overhead_s'] + 8.0) / DAY
	cat, ra_c, dec_c = _find_sunlit_overhead_satellite(MOA,t_hit,mean_motion=15.1,std_mag=8.5,
													   norad_id=94001,name='RUNNER-LEO')
	req_c = make_request('look','runner-field',[{'filter': 'R','exptime': 60,'count': 2}],3,ra=ra_c,dec=dec_c)

	epoch_iso = Time(t_hit,format='mjd').isot[:19] + '.000000'
	sat_row = _circular_omm(94001,'RUNNER-LEO',
							math.degrees(cat.sats[0].inclo),math.degrees(cat.sats[0].nodeo),
							math.degrees(cat.sats[0].mo),cat.sats[0].no_kozai * 1440.0 / (2.0 * math.pi),
							epoch_iso,8.5)
	(viewer / 'satellites' / 'catalog.json').write_text(json.dumps({'updated_utc': iso_now,'satellites': [sat_row]}))
	(viewer / 'weather_state.json').write_text(json.dumps({
		'updated_utc': iso_now,'wind_speed_kmh': 10.0,'wind_gust_kmh': 14.0,'humidity_pct': 45.0,'rain_rate_mm_h': 0.0
	}))
	(viewer / 'aurora_state.json').write_text(json.dumps({
		'updated_utc': iso_now,'active': False,'level': 'none','intensity': 0.05,
		'avoid_zone': {'enabled': False,'az_min_deg': 120.0,'az_max_deg': 240.0,'max_alt_deg': 0.0,'allow_too': True}
	}))
	pool_p = work / 'pool_moa.json'
	pool_p.write_text(json.dumps({'telescope': 'moa','date': '2026-12-11','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req_c]}))

	runner = Runner('moa',str(pool_p),str(viewer),str(out),work=str(work))
	s1 = runner.step(now_s=now_s)
	assert s1['action'] == 'open_dome'
	s2 = runner.step(now_s=now_s + 30.0)
	assert s2['action'] == 'start'
	assert s2['block']['possible_satellite_contamination'] is True
	assert s2['block']['satellite_crossings'][0]['norad_id'] == 94001
	assert len(s2['block']['satellite_crossings'][0]['tle_line1']) == 69
	assert len(s2['block']['satellite_crossings'][0]['tle_line2']) == 69
	assert s2['block']['possible_aurora_illumination'] is False

	# Report exposure 1 while quiet (crossed by faint LEO), then activate geomagnetic storm before exposure 2 completes
	obs_root = str(work / 'observation')
	write_result(obs_root,'moa',req_c['id'],1,'good',date='2026-12-11',filter='R',exptime_s=60.0,
				 start_utc=Time(t_step + 30.0 / DAY,format='mjd').isot[:19] + 'Z',
				 end_utc=Time(t_step + 90.0 / DAY,format='mjd').isot[:19] + 'Z')
	s_mid = runner.step(now_s=now_s + 100.0)
	assert s_mid['exposure_results'][0].get('possible_satellite_contamination') is True
	assert s_mid['exposure_results'][0]['satellite_crossings'][0]['tle_line1'].startswith('1 94001')
	assert not s_mid['exposure_results'][0].get('possible_aurora_illumination')

	# Aurora flares up outside the avoidance zone (northern/high target -> block continues, but exposure 2 & block are flagged)
	iso_aur = Time(t_step + 180.0 / DAY,format='mjd').isot[:19] + 'Z'
	(viewer / 'aurora_state.json').write_text(json.dumps({
		'updated_utc': iso_aur,'active': True,'level': 'storm','intensity': 0.80,
		'avoid_zone': {'enabled': True,'az_min_deg': 160.0,'az_max_deg': 200.0,'max_alt_deg': 20.0,'allow_too': True},
		'noaa': {'kp': 6.33,'hemi_power_south_gw': 96.0,'ovation_horizon_max': 68.0},
		'camera': {'score_sigma': 10.5,'red_excess': 0.17,'green_excess': 0.06}
	}))
	(viewer / 'weather_state.json').write_text(json.dumps({
		'updated_utc': iso_aur,'wind_speed_kmh': 10.0,'wind_gust_kmh': 14.0,'humidity_pct': 45.0,'rain_rate_mm_h': 0.0
	}))
	write_result(obs_root,'moa',req_c['id'],2,'good',date='2026-12-11',filter='R',exptime_s=60.0,
				 start_utc=Time(t_step + 170.0 / DAY,format='mjd').isot[:19] + 'Z',
				 end_utc=Time(t_step + 230.0 / DAY,format='mjd').isot[:19] + 'Z')
	s3 = runner.step(now_s=now_s + 240.0)
	by_exp = {r['exposure']: r for r in s3['exposure_results']}
	assert by_exp[1].get('possible_satellite_contamination') is True
	assert by_exp[1]['satellite_crossings'][0]['name'] == 'RUNNER-LEO'
	assert not by_exp[2].get('possible_satellite_contamination')
	assert by_exp[2].get('possible_aurora_illumination') is True
	assert by_exp[2]['aurora_illumination']['level'] == 'storm'
	assert s3['tonight'][-1].get('possible_aurora_illumination') is True

	# Confirm History JSONL records both satellite TLE and aurora illumination on exposure/block records
	hist_lines = [json.loads(line) for line in (out / 'history.jsonl').read_text().splitlines() if line.strip()]
	exp_recs = {r['exposure']: r for r in hist_lines if r.get('kind') == 'exposure'}
	blk_recs = [r for r in hist_lines if r.get('kind') == 'block']
	assert exp_recs[1]['possible_satellite_contamination'] is True
	assert len(exp_recs[1]['satellite_crossings'][0]['tle_line2']) == 69
	assert exp_recs[2]['possible_aurora_illumination'] is True
	assert blk_recs[-1]['possible_satellite_contamination'] is True
	assert blk_recs[-1]['possible_aurora_illumination'] is True


def test_geonet_mmi_attenuation_and_human_approval_latch(tmp_path):
	import sys
	feeds_dir = '/Users/rridden/Documents/work/code/mt_john/mjo_feeds'
	if feeds_dir not in sys.path:
		sys.path.insert(0,feeds_dir)
	import earthquakes as eq

	now_s = 1796959800.0
	iso_ev = eq.fmt_utc(now_s - 45.0)
	# 1. Minor distant earthquake (M3.6 near Seddon, ~378 km NE) + deleted M6.4 event -> no closure, no watch
	g_minor = {
		'type': 'FeatureCollection',
		'features': [
			{
				'type': 'Feature',
				'geometry': {'type': 'Point','coordinates': [174.02,-41.80]},
				'properties': {'publicID': '2026minor','time': iso_ev,'depth': 12.0,'magnitude': 3.6,'mmi': 3,'locality': '15 km south of Seddon','quality': 'best'}
			},
			{
				'type': 'Feature',
				'geometry': {'type': 'Point','coordinates': [170.30,-44.10]},
				'properties': {'publicID': '2026deleted','time': iso_ev,'depth': 8.0,'magnitude': 6.4,'mmi': 7,'locality': '10 km west of Tekapo','quality': 'deleted'}
			}
		]
	}
	evs_minor = eq.parse_quakes(g_minor,now_s)
	assert len(evs_minor) == 1 and evs_minor[0]['public_id'] == '2026minor'
	st_minor, latch0, changed0 = eq.evaluate_quake_state(evs_minor,{'max_mmi_50km': 1.0,'max_mmi_150km': 2.0},now_s)
	assert st_minor['close'] is False and st_minor['awaiting_approval'] is False and not changed0

	# 2. Regional damaging earthquake near Twizel (M6.2 at -44.26, 169.95, ~51 km SW of Mt John, depth 10 km) latches closed
	g_twizel = {
		'type': 'FeatureCollection',
		'features': [
			{
				'type': 'Feature',
				'geometry': {'type': 'Point','coordinates': [169.95,-44.26]},
				'properties': {'publicID': '2026twizel','time': iso_ev,'depth': 10.0,'magnitude': 6.2,'mmi': 7,'locality': '15 km west of Twizel','quality': 'preliminary'}
			}
		]
	}
	evs_tw = eq.parse_quakes(g_twizel,now_s)
	assert evs_tw[0]['site_mmi_est'] >= 6.0 and evs_tw[0]['triggers_close'] is True
	st_tw, latch1, changed1 = eq.evaluate_quake_state(evs_tw,{},now_s,latch=latch0)
	assert st_tw['close'] is True and st_tw['awaiting_approval'] is True and changed1

	# Even 8 hours later with zero remaining events in GeoNet, the latch NEVER auto-clears without human approval
	st_8h, latch_8h, _ = eq.evaluate_quake_state([],{},now_s + 8 * 3600.0,latch=latch1)
	assert st_8h['close'] is True and st_8h['awaiting_approval'] is True

	# Save latch + state to tmp_path and test human approval (including 60-min sensor rolling window suppression + aftershock re-lock)
	eq.save_latch(latch_8h,tmp_path)
	(tmp_path / 'quake_state.json').write_text(__import__('json').dumps(dict(st_tw,measured={'max_mmi_50km': 6.2,'max_mmi_150km': 6.2})))
	orig_fetch = eq.fetch_geojson
	try:
		eq.fetch_geojson = lambda *a, **kw: (_ for _ in ()).throw(OSError('offline during local summit inspection'))
		st_app = eq.approve_reopen(by='Ryan Ridden',note='All mounts and domes checked and secure',viewer=tmp_path,now_s=now_s + 1500.0)
	finally:
		eq.fetch_geojson = orig_fetch
	assert st_app['close'] is False and st_app['awaiting_approval'] is False
	assert st_app['last_approval']['approved_by'] == 'Ryan Ridden'

	# Pre-approval 60-min sensor rolling peak (6.2) does NOT falsely re-latch, while a stronger aftershock peak (6.8) DOES re-latch
	approved_latch = eq.load_latch(tmp_path)
	g_same_sens = {'type': 'FeatureCollection','features': [{'type': 'Feature','geometry': {'type': 'Point','coordinates': [170.10,-44.25]},'properties': {'mmi': 6.2}}]}
	st_same, latch_same, _ = eq.evaluate_quake_state([],eq.parse_measured_intensity(g_same_sens),now_s + 1800.0,latch=approved_latch)
	assert st_same['close'] is False
	g_aftershock_sens = {'type': 'FeatureCollection','features': [{'type': 'Feature','geometry': {'type': 'Point','coordinates': [170.10,-44.25]},'properties': {'mmi': 6.8}}]}
	st_re, _, _ = eq.evaluate_quake_state([],eq.parse_measured_intensity(g_aftershock_sens),now_s + 1900.0,latch=latch_same)
	assert st_re['close'] is True and st_re['awaiting_approval'] is True

	# 3. Extended Alpine Fault rupture (Mw 8.0 initiating ~180 km SW near Haast, Wells & Coppersmith half-rupture ~95 km)
	assert eq.estimate_site_mmi(8.0,180.0,12.0) >= 7.5


def test_runner_earthquake_emergency_closure_and_human_approval(tmp_path):
	import json
	import sys
	feeds_dir = '/Users/rridden/Documents/work/code/mt_john/mjo_feeds'
	if feeds_dir not in sys.path:
		sys.path.insert(0,feeds_dir)
	import earthquakes as eq
	from otehiwai_po.run import Runner

	viewer = tmp_path / 'viewer'
	(viewer / 'satellites').mkdir(parents=True)
	(viewer / 'history').mkdir(parents=True)
	work = tmp_path / 'work'
	work.mkdir()
	out = tmp_path / 'out'

	t_step = M0 + 0.03
	now_s = float(Time(t_step,format='mjd').unix)
	t_ast = Time(t_step,format='mjd')
	c_zen = SkyCoord(alt=48.0 * u.deg,az=95.0 * u.deg,frame=AltAz(obstime=t_ast,location=MOA.location)).icrs
	req = make_request('fink','quake-test-sn',[{'filter': 'R','exptime': 120,'count': 3}],1,ra=c_zen.ra.deg,dec=c_zen.dec.deg)

	def write_wx(ts):
		iso = Time(ts,format='unix').isot[:19] + 'Z'
		(viewer / 'weather_state.json').write_text(json.dumps({
			'updated_utc': iso,'wind_speed_kmh': 12.0,'wind_gust_kmh': 16.0,'humidity_pct': 42.0,'rain_rate_mm_h': 0.0
		}))

	write_wx(now_s)
	(viewer / 'quake_state.json').write_text(json.dumps({
		'updated_utc': Time(now_s,format='unix').isot[:19] + 'Z',
		'close': False,'level': 'none','summary': 'No damaging regional earthquakes','reasons': []
	}))
	pool_p = work / 'pool_moa.json'
	pool_p.write_text(json.dumps({'telescope': 'moa','date': '2026-12-11','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req]}))

	runner = Runner('moa',str(pool_p),str(viewer),str(out),work=str(work))
	assert runner.step(now_s=now_s)['action'] == 'open_dome'
	s_run = runner.step(now_s=now_s + 30.0)
	assert s_run['action'] == 'start' and s_run['block']['name'] == 'quake-test-sn'

	# Regional damaging earthquake arrives at t + 60 s -> running block aborts immediately and dome closes for earthquake
	t_quake = now_s + 60.0
	iso_q = Time(t_quake,format='unix').isot[:19] + 'Z'
	write_wx(t_quake)
	q_trig = {
		'updated_utc': iso_q,
		'close': True,
		'level': 'close',
		'requires_human_approval': True,
		'awaiting_approval': True,
		'latched_utc': iso_q,
		'last_trigger_utc': iso_q,
		'reasons': ['earthquake M6.2 15 km west of Twizel (36 km SSW of Mt John, depth 10 km, est. MMI 6.3) — awaiting human check and approval'],
		'trigger_event': {'public_id': '2026twizel','time_utc': iso_q,'magnitude': 6.2,'locality': '15 km west of Twizel','site_mmi_est': 6.3}
	}
	(viewer / 'quake_state.json').write_text(json.dumps(q_trig))
	eq.save_latch({
		'latched': True,'latched_utc': iso_q,'trigger_utc': iso_q,
		'trigger_event': q_trig['trigger_event'],'trigger_reasons': q_trig['reasons'],
		'approved_utc': None,'approved_by': None,'approved_note': None,'cleared_event_ids': []
	},viewer)
	s_close = runner.step(now_s=t_quake)
	assert s_close['action'] == 'close_dome'
	assert 'earthquake' in s_close['reason']
	assert s_close['then'] == 'close'
	assert s_close['tonight'][-1]['status'] == 'aborted'
	assert 'earthquake' in (s_close['tonight'][-1]['reason'] or '')

	# Even 2.5 hours later (well past any 1-hour timer) AND with quake_state.json missing (external internet down),
	# runner NEVER auto-reopens without human approval
	(viewer / 'quake_state.json').unlink()
	t_2h = t_quake + 2.5 * 3600.0
	write_wx(t_2h)
	runner2 = Runner('moa',str(pool_p),str(viewer),str(out),work=str(work))
	s_locked = runner2.step(now_s=t_2h)
	assert s_locked['action'] == 'close'
	assert any('awaiting human check and approval' in r for r in (s_locked['reason'] or []))
	assert s_locked['closures'] and s_locked['closures'][-1]['reasons'][0] == 'earthquake'

	# Even an unauthenticated close=False quake_state.json without last_approval cannot clear the runner's latch
	(viewer / 'quake_latch.json').unlink()
	(viewer / 'quake_state.json').write_text(json.dumps({
		'updated_utc': Time(t_2h + 30.0,format='unix').isot[:19] + 'Z',
		'close': False,'level': 'none','last_approval': None,'reasons': []
	}))
	write_wx(t_2h + 30.0)
	s_still_locked = runner2.step(now_s=t_2h + 30.0)
	assert s_still_locked['action'] == 'close'

	# Human staff physically checks telescopes and runs approve_reopen -> latch clears and dome reopens
	t_approve = t_2h + 120.0
	orig_fetch = eq.fetch_geojson
	try:
		eq.fetch_geojson = lambda url, etag=None, **kw: ({'type': 'FeatureCollection','features': []},etag)
		eq.approve_reopen(by='Ryan Ridden',note='MOA and B&C mounts, mirrors, and domes inspected and secure',viewer=viewer,now_s=t_approve)
	finally:
		eq.fetch_geojson = orig_fetch
	write_wx(t_approve)
	s_reopen = runner2.step(now_s=t_approve)
	assert s_reopen['action'] == 'open_dome'


def test_runner_publishes_a_queue_whose_first_target_is_blocked_by_a_satellite(tmp_path):
	import json
	from otehiwai_po.run import Runner
	viewer = tmp_path / 'viewer'
	(viewer / 'satellites').mkdir(parents=True)
	t = M0 + 0.1
	iso_t = Time(t,format='mjd').isot[:19] + 'Z'
	cat, ra, dec = _find_sunlit_overhead_satellite(MOA,t + 60.0 / DAY,mean_motion=2.0,std_mag=0.0,norad_id=96001,name='SLOW-BRIGHT')
	req = make_request('look','blocked-head',[{'filter': 'R','exptime': 120,'count': 2}],3,ra=ra,dec=dec)
	json.dump({'telescope': 'moa','date': '2026-12-11','night_mjd': [M0,M1],'built_mjd': M0,'requests': [req],'errors': {}},open(tmp_path / 'pool_moa.json','w'))
	runner = Runner('moa',str(tmp_path / 'pool_moa.json'),str(viewer),str(tmp_path / 'out'),work=str(tmp_path))
	runner.load()
	blk = {'i': 0,'start_mjd': t,'overhead_s': 0.0,'exposures': [['R',120.0],['R',120.0]],'pointing': [None,None]}
	runner.dsp.sat_catalog = cat
	assert runner.dsp.evaluate_satellites(blk)['blocked'] is True   # the streak no short hold clears
	assert blk['possible_satellite_contamination'] is True and blk['satellite_crossings'][0]['norad_id'] == 96001 and blk['satellite_hold_s'] == 0.0
	import otehiwai_po.run as run_module
	keep = run_module.load_viewer_catalog
	run_module.load_viewer_catalog = lambda viewer: cat
	try:
		# no live weather: closed, with the blocked target first in the projected queue
		out = runner.step(now_s=float(Time(t,format='mjd').unix))
	finally:
		run_module.load_viewer_catalog = keep
	assert out['action'] == 'close' and out['queue'][0]['id'] == req['id']
	assert out['queue'][0]['possible_satellite_contamination'] is True and out['queue'][0]['satellite_crossings']
