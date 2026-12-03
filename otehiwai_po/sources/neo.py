"""
NEA alerts: unconfirmed near-Earth object candidates on the MPC NEOCP, through JPL Scout (one list request, then an
ephemeris from site 474 for each object kept). Kept: V at or brighter than max_mag, and a 3-sigma position
uncertainty inside max_unc_fov_fraction of the field half-width. Each becomes a target-of-opportunity request
(priority 0, interrupts) with exposures short enough not to trail (the telescope's max_trail_arcsec) filling
block_s.
Parsing follows the Scout API documentation (ssd-api.jpl.nasa.gov/doc/scout.html); not yet checked against a live
response.
"""
import numpy as np
from astropy.time import Time
from astropy.coordinates import Angle
import astropy.units as u
from ..request import make_request
from .cache import cached, get_json

SCOUT_URL = 'https://ssd-api.jpl.nasa.gov/scout.api'


def angle(v,unit):
	"""
	Degrees from a number or a sexagesimal string (unit: u.hourangle or u.deg).
	"""
	try:
		return float(v) * (15.0 if unit is u.hourangle else 1.0)
	except (TypeError,ValueError):
		return Angle(str(v),unit=unit).deg


def fetch_list():
	return get_json(SCOUT_URL)


def fetch_ephemeris(name,mpc_code,mjd0,mjd1,step='10m'):
	"""
	Scout ephemeris of one object from the site: {'mjd', 'ra', 'dec'} (deg), or None if it cannot be read.
	"""
	q = (f'{SCOUT_URL}?tdes={name}&obs-code={mpc_code}&eph-start={Time(mjd0,format="mjd").isot[:19]}'
		 f'&eph-stop={Time(mjd1,format="mjd").isot[:19]}&eph-step={step}')
	e = get_json(q)
	rows = e.get('eph') or []
	out = {'mjd': [],'ra': [],'dec': []}
	for r in rows:
		m = r.get('median',r)
		try:
			out['mjd'].append(Time(str(r['time']).replace(' ','T')).mjd)
			out['ra'].append(angle(m['ra'],u.hourangle) if isinstance(m['ra'],str) and ':' in m['ra'] else float(m['ra']))
			out['dec'].append(angle(m['dec'],u.deg))
		except (KeyError,ValueError):
			return None
	return out if len(out['mjd']) >= 2 else None


def select(rows,telescope,cfg):
	"""
	Scout rows that can be observed: bright enough, position known well enough for the field.
	"""
	half = 60.0 * np.sqrt(telescope.fov_deg2) / 2      # arcmin
	keep = []
	for r in rows:
		try:
			v, unc = float(r['Vmag']), float(r['unc'])
		except (KeyError,TypeError,ValueError):
			continue
		if v <= cfg['max_mag'] and 3 * unc <= cfg['max_unc_fov_fraction'] * half:
			keep.append(r)
	return keep


def requests(telescope,cfg,cache_dir,night_mjd0,night_mjd1,now_mjd=None):
	"""
	NEOCP requests for the rest of the night.
	"""
	lst = cached(cache_dir,'scout',cfg['poll_s'],fetch_list)
	rows = select(lst.get('data',[]),telescope,cfg)
	t0 = max(night_mjd0,now_mjd or night_mjd0)
	out = []
	for r in rows:
		name = r['objectName']
		tr = cached(cache_dir,f'scout_eph_{name}',cfg['poll_s'],
					lambda: fetch_ephemeris(name,telescope.mpc_code,t0,night_mjd1) or {})
		if not tr:
			print(f'neo: no ephemeris for {name}',flush=True)
			continue
		rate = float(r.get('rate') or 0)
		if telescope.exptime_s:   # the telescope's standard exposure; needs tracking at the object's rate
			exp = float(telescope.exptime_s)
		else:
			exp = float(min(telescope.max_exptime(rate),cfg.get('max_exptime_s',300)))
			exp = max(1.0,np.floor(exp))
		count = max(1,int(cfg['block_s'] // (exp + telescope.readout_s)))
		out.append(make_request('neo',name,[{'filter': cfg['filter'],'exptime': exp,'count': count}],cfg['priority'],
								track=tr,too=cfg['too'],magnitude=float(r['Vmag']),rate=rate,
								windows=[[t0,night_mjd1]],source='NEOCP via JPL Scout',
								meta=dict({k: r.get(k) for k in ('neoScore','phaScore','unc','nObs','arc','rating')},
										  needs_nonsidereal=bool(rate * exp / 60 > telescope.max_trail_arcsec))))
	return out
