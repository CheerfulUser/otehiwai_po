"""
LOOK project comets (LCO NEOexchange LOOK page): the active list with the original scheduler's magnitude, declination
and name priorities, exposures from the telescope's detector model (exptime.plan) at the programme's target S/N
within the telescope's exposure limits and the trailing limit, one visit per night.
Each target follows its JPL Horizons track through the night (fetch_horizons; cached per target and night), so the
schedule gives its real position at any moment; without one, the page's position.
"""
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from ..request import make_request
from ..exptime import exposures, bands_for, snr_for
from .cache import cached

LOOK_URL = 'https://neoexchange.lco.global/lookproject/'
HORIZONS_URL = 'https://ssd.jpl.nasa.gov/api/horizons.api'


def horizons_command(name):
	"""The Horizons COMMAND for a LOOK name: a number alone for a numbered asteroid, the current apparition of a
	comet (CAP; NOFRAG), else the designation."""
	import re
	n = str(name).strip()
	if re.fullmatch(r'\d+',n):
		return f'{n};'
	if re.match(r'^[CPDI]/',n) or re.fullmatch(r'\d+[PDI](/.*)?',n):
		return f'DES={n};CAP;NOFRAG;'
	return f'DES={n};'


def fetch_horizons(name,mpc_code,mjd0,mjd1,step='20m'):
	"""
	JPL Horizons astrometric RA, Dec (ICRF, deg) of a solar-system object from the site (MPC code) between mjd0 and
	mjd1: {'mjd', 'ra', 'dec'}, or None if Horizons does not resolve the name.
	"""
	import subprocess, json as _json
	from astropy.time import Time
	q = {'format': 'json','COMMAND': f"'{horizons_command(name)}'",'OBJ_DATA': 'NO','MAKE_EPHEM': 'YES','EPHEM_TYPE': 'OBSERVER',
		 'CENTER': f"'{mpc_code}@399'",'START_TIME': f"'{Time(mjd0,format='mjd').iso[:16]}'",'STOP_TIME': f"'{Time(mjd1,format='mjd').iso[:16]}'",
		 'STEP_SIZE': f"'{step}'",'QUANTITIES': "'1'",'ANG_FORMAT': 'DEG','CSV_FORMAT': 'YES'}
	cmd = ['curl','-s','-m','60','-G',HORIZONS_URL] + sum((['--data-urlencode',f'{k}={v}'] for k, v in q.items()),[])
	res = _json.loads(subprocess.run(cmd,capture_output=True,text=True,check=True).stdout).get('result','')
	if '$$SOE' not in res:
		return None
	out = {'mjd': [],'ra': [],'dec': []}
	for line in res.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines():
		f = [x.strip() for x in line.split(',')]
		try:
			t = Time(f[0].replace('-Jan-','-01-').replace('-Feb-','-02-').replace('-Mar-','-03-').replace('-Apr-','-04-').replace('-May-','-05-')
					 .replace('-Jun-','-06-').replace('-Jul-','-07-').replace('-Aug-','-08-').replace('-Sep-','-09-').replace('-Oct-','-10-')
					 .replace('-Nov-','-11-').replace('-Dec-','-12-'))
			out['mjd'].append(float(t.mjd)); out['ra'].append(float(f[3])); out['dec'].append(float(f[4]))
		except (ValueError,IndexError):
			continue
	return out if len(out['mjd']) > 1 else None


def fetch_look():
	"""
	The LOOK page's active and new tables as lists of row dicts.
	"""
	import pandas as pd
	t = pd.read_html(LOOK_URL)
	return {'active': t[0].to_dict('records'),'new': t[1].to_dict('records')}


def look_priority(row,cfg):
	"""
	Priority as look_targets.look_priority: 3 by default, by V magnitude band, then by name.
	"""
	p = 3
	v = row['V Mag.']
	for band, pr in cfg['mag_priority']:
		a, b = sorted(float(x) for x in band.split('-'))
		if a < v < b:
			p = int(pr)
	for key, pr in cfg['name_priority']:
		if key in str(row['Target Name']):
			p = int(pr)
	return p


def priority_time(priority):
	"""
	Block length as look_targets.priority_time: 30 min for priority above 3, otherwise 5 min.
	"""
	return 30 * 60 if priority > 3 else 5 * 60


def track_for(name,telescope,cache_dir,mjd0,mjd1,poll_s):
	"""The night's Horizons track of a LOOK target, cached per target and night (one query a day), or None."""
	import re, time
	safe = re.sub(r'[^A-Za-z0-9]+','_',str(name))
	def fetch():
		time.sleep(0.5)   # gentle on Horizons: the first build of a night asks for every target
		return fetch_horizons(name,telescope.mpc_code,mjd0 - 0.05,mjd1 + 0.05) or {}
	return cached(cache_dir,f'horizons_{safe}_{int(mjd0)}',poll_s,fetch) or None


def requests(telescope,cfg,cache_dir,table=None,created=None,night_mjd0=None,night_mjd1=None):
	"""
	LOOK requests for the telescope. table: rows already in hand (replay), else the cached page. With the night's
	bounds, each target follows its JPL Horizons track through the night (its real position at any time), else the
	page's position.
	"""
	rows = table if table is not None else cached(cache_dir,'look',cfg['poll_s'],fetch_look)['active']
	out = []
	for row in rows:
		v = float(row['V Mag.'])
		dec_deg = int(str(row['Dec.']).split(' ')[0]) if isinstance(row['Dec.'],str) else row['Dec.']
		if not (cfg['min_mag'] < v < cfg['max_mag']) or dec_deg >= cfg['max_dec_deg']:
			continue
		if isinstance(row['R.A.'],str):
			c = SkyCoord(row['R.A.'],row['Dec.'],unit=(u.hourangle,u.deg))
			ra, dec = c.ra.deg, c.dec.deg
		else:
			ra, dec = float(row['R.A.']), float(row['Dec.'])
		rate = float(row['Rate ("/min)'])
		pr = row.get('priority') or look_priority(row,cfg)
		exps = exposures(telescope,bands_for(cfg,telescope),v,snr_for(cfg,telescope),block_s=priority_time(pr),rate=rate)
		exp = exps[0]['exptime']
		meta = {'needs_nonsidereal': bool(rate * exp / 60 > telescope.max_trail(exps[0]['filter']))}
		track = track_for(row['Target Name'],telescope,cache_dir,night_mjd0,night_mjd1,cfg.get('ephemeris_poll_s',43200)) \
			if night_mjd0 is not None and cfg.get('ephemeris','horizons') == 'horizons' else None
		pos = dict(track=track) if track and track.get('mjd') else dict(ra=ra,dec=dec)
		out.append(make_request('look',str(row['Target Name']),exps,pr,**pos,magnitude=v,rate=rate,
								visits=cfg['visits_per_night'],cadence_s=None,created=created,source='LOOK',meta=meta))
	return out
