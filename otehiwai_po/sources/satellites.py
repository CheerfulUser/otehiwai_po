"""
Target specific Earth satellites for photometric or astrometric observations (programmes.json 'satellite'):
- Slow / high-orbit satellites (HEO, GEO, cislunar; sky rate within max_nonsidereal_rate_arcsec_min on telescopes with
  nonsidereal_tracking) are scheduled as tracked moving-target blocks along their topocentric J2000 ephemeris track.
- Fast LEO satellites (or any satellite on a sidereal-only telescope such as MOA) are scheduled as sidereal 'ambush'
  (point-and-wait) blocks: the telescope points sidereally to the sunlit pass waypoint ahead of time and opens the
  shutter across the predicted crossing so stationary field stars provide an unstreaked astrometric/photometric frame.
"""
import math
import numpy as np
from astropy.coordinates import SkyCoord, FK5
from astropy.time import Time
import astropy.units as u
from ..request import make_request
from ..exptime import bands_for, standard
from ..satellites import load_viewer_catalog, airmass_ky, K_V_MAG_AIRMASS, DAY


def teme_to_icrs(ra_deg,dec_deg,mjd):
	"""Precess mean equinox-of-date / TEME (ra, dec) back to ICRS J2000 so Dispatcher's forward precession lands on the satellite."""
	t = Time(np.asarray(mjd,dtype=float),format='mjd')
	c = SkyCoord(np.asarray(ra_deg,dtype=float) * u.deg,np.asarray(dec_deg,dtype=float) * u.deg,frame=FK5(equinox=t)).icrs
	return c.ra.deg, c.dec.deg


def find_sunlit_passes(catalog,norad_id,telescope,mjd0,mjd1,min_alt_deg=None,step_s=20.0):
	"""
	Sunlit passes of NORAD object `norad_id` above `min_alt_deg` during [mjd0, mjd1]. Returns list of pass dicts with
	start_mjd, end_mjd, culm_mjd, max_alt_deg, and fine (2 s LEO / 20 s HEO) topocentric J2000 track.
	"""
	if catalog is None or len(catalog) == 0:
		return []
	idx = np.where(catalog.norad_id == int(norad_id))[0]
	if not len(idx):
		return []
	sub = catalog.subset(idx[:1])
	alt_lim = float(min_alt_deg if min_alt_deg is not None else (telescope.science_min_alt_deg or telescope.min_alt_deg or 20.0))
	m_grid = np.arange(mjd0,mjd1 + step_s / DAY,step_s / DAY)
	p = sub.propagate_topocentric(telescope,m_grid)
	vis = p['ok'][0] & (p['alt_deg'][0] >= alt_lim) & (p['f_sun'][0] > 0.1)
	if not vis.any():
		return []

	# Group contiguous visible intervals
	edges = np.diff(vis.astype(int))
	starts = list(np.where(edges == 1)[0] + 1)
	ends = list(np.where(edges == -1)[0])
	if vis[0]:
		starts = [0] + starts
	if vis[-1]:
		ends = ends + [len(vis) - 1]

	passes = []
	for i0, i1 in zip(starts,ends):
		t_a = max(mjd0,m_grid[max(0,i0 - 1)])
		t_b = min(mjd1,m_grid[min(len(m_grid) - 1,i1 + 1)])
		if (t_b - t_a) * DAY < 15.0:
			continue
		k_peak = i0 + int(np.argmax(p['alt_deg'][0,i0:i1 + 1]))
		rate_peak = float(p['rate_arcsec_s'][0,k_peak])
		fine_dt = 2.0 if rate_peak > 120.0 else 20.0
		mf = np.arange(t_a,t_b + fine_dt / DAY,fine_dt / DAY)
		pf = sub.propagate_topocentric(telescope,mf)
		vf = pf['ok'][0] & (pf['alt_deg'][0] >= alt_lim) & (pf['f_sun'][0] > 0.1)
		if vf.sum() < 2:
			continue
		valid_idx = np.where(vf)[0]
		mf = mf[valid_idx]
		kp = int(np.argmax(pf['alt_deg'][0,valid_idx]))
		k_abs = valid_idx[kp]
		ra_icrs, dec_icrs = teme_to_icrs(pf['ra_deg'][0,valid_idx],pf['dec_deg'][0,valid_idx],mf)
		X = float(airmass_ky(pf['alt_deg'][0,k_abs]))
		v_mag = float(pf['mag_above_atm'][0,k_abs]) + K_V_MAG_AIRMASS * (X - 1.0)
		passes.append({
			'norad_id': int(sub.norad_id[0]),
			'name': str(sub.name[0]),
			'category': str(sub.category[0]),
			'start_mjd': float(mf[0]),
			'end_mjd': float(mf[-1]),
			'culm_mjd': float(mf[kp]),
			'culm_ra_deg': float(ra_icrs[kp]),
			'culm_dec_deg': float(dec_icrs[kp]),
			'max_alt_deg': round(float(pf['alt_deg'][0,k_abs]),1),
			'apparent_mag': round(v_mag,2),
			'rate_arcsec_s': round(float(pf['rate_arcsec_s'][0,k_abs]),1),
			'range_km': round(float(pf['range_km'][0,k_abs]),0),
			'track': {'mjd': [float(x) for x in mf],'ra': [float(x) for x in ra_icrs],'dec': [float(x) for x in dec_icrs]}
		})
	return passes


def requests(telescope,cfg,viewer_dir,night_mjd0,night_mjd1,now_mjd=None,catalog=None):
	"""
	Build observation requests for target satellites configured in programmes.json ('satellite.targets': list of NORAD IDs
	or {'norad_id', 'name', 'visits'}).
	"""
	targets = cfg.get('targets') or []
	if not targets:
		return []
	cat = catalog or load_viewer_catalog(viewer_dir,prefer_full=True)
	if cat is None or len(cat) == 0:
		return []

	t0 = max(night_mjd0,now_mjd or night_mjd0)
	max_nonsid_min = float(cfg.get('max_nonsidereal_rate_arcsec_min',3600.0))   # up to 60 "/s (1 deg/min) non-sidereal
	ambush_lead_s = float(cfg.get('ambush_lead_s',90.0))
	ambush_window_s = float(cfg.get('ambush_window_s',120.0))
	max_passes = int(cfg.get('max_passes_per_target',2))
	bands = [telescope.band_map.get(b,b) for b in bands_for(cfg,telescope)]
	out = []

	for entry in targets:
		nid = int(entry['norad_id']) if isinstance(entry,dict) else int(entry)
		passes = find_sunlit_passes(cat,nid,telescope,t0,night_mjd1,min_alt_deg=cfg.get('min_alt_deg'))
		# Pick highest-elevation sunlit passes first
		passes.sort(key=lambda p: -p['max_alt_deg'])
		for p_idx, ps in enumerate(passes[:max_passes],start=1):
			rate_min = ps['rate_arcsec_s'] * 60.0
			can_track = bool(telescope.nonsidereal_tracking and rate_min <= max_nonsid_min)
			if can_track:
				from ..exptime import exposures
				exps = exposures(telescope,bands,ps['apparent_mag'],cfg.get('snr',10),count=cfg.get('count',3),rate=rate_min)
				label = f"{ps['name']} ({nid})" if len(passes[:max_passes]) == 1 else f"{ps['name']} ({nid} pass {p_idx})"
				req = make_request(
					'satellite',label,exps,cfg.get('priority',2),
					track=ps['track'],too=bool(cfg.get('too',False)),
					magnitude=ps['apparent_mag'],rate=rate_min,
					windows=[[ps['start_mjd'],ps['end_mjd']]],
					source=f"CelesTrak NORAD {nid}",
					meta={'norad_id': nid,'tracking_strategy': 'nonsidereal','needs_nonsidereal': True,
						  'rate_arcsec_s': ps['rate_arcsec_s'],'range_km': ps['range_km'],'max_alt_deg': ps['max_alt_deg']}
				)
				out.append(req)
			else:
				# Sidereal ambush ('point-and-wait') at pass culmination
				fov_side_arcsec = 3600.0 * math.sqrt(telescope.fov_deg2 or 0.16)
				cross_s = fov_side_arcsec / max(ps['rate_arcsec_s'],1.0)
				want_exp = max(float(telescope.min_exptime_s or 1.0),min(15.0,max(2.0,1.5 * cross_s)))
				t_exp = standard(want_exp,getattr(telescope,'standard_exptimes_s',None),telescope.max_exptime_s)
				t_exp = int(t_exp) if float(t_exp).is_integer() else t_exp
				# Sequence of rapid exposures bracketed around culmination in primary band
				n_frames = max(1,min(5,int(round(30.0 / max(t_exp + telescope.readout_s,1.0)))))
				exps = [{'filter': bands[0],'exptime': t_exp,'count': n_frames,'snr': None,'snr_target': None,
						 'basis': 'ambush_crossing','limit': None}]
				w_start = max(t0,ps['culm_mjd'] - ambush_lead_s / DAY)
				w_end = min(night_mjd1,ps['culm_mjd'] + ambush_window_s / DAY)
				if w_end <= w_start:
					continue
				culm_iso = Time(ps['culm_mjd'],format='mjd').isot[:19] + 'Z'
				label = f"{ps['name']} ({nid} ambush {culm_iso[11:16]})"
				req = make_request(
					'satellite',label,exps,cfg.get('priority',1),
					ra=ps['culm_ra_deg'],dec=ps['culm_dec_deg'],
					too=bool(cfg.get('too',False)),
					magnitude=ps['apparent_mag'],rate=0.0,
					windows=[[w_start,w_end]],
					source=f"CelesTrak NORAD {nid}",
					meta={'norad_id': nid,'tracking_strategy': 'sidereal_ambush','needs_nonsidereal': False,
						  'crossing_utc': culm_iso,'rate_arcsec_s': ps['rate_arcsec_s'],
						  'range_km': ps['range_km'],'max_alt_deg': ps['max_alt_deg']}
				)
				out.append(req)
	return out
