"""
LOOK project comets (LCO NEOexchange LOOK page): the active list with the original scheduler's magnitude, declination
and name priorities, exposures from the telescope's detector model (exptime.plan) at the programme's target S/N
within the telescope's exposure limits and the trailing limit, one visit per night.
Comets move slowly (rates of order 1 "/min, a few arcmin in a night), so each is placed at the page's position.
"""
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from ..request import make_request
from ..exptime import exposures, bands_for, snr_for
from .cache import cached

LOOK_URL = 'https://neoexchange.lco.global/lookproject/'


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


def requests(telescope,cfg,cache_dir,table=None,created=None):
	"""
	LOOK requests for the telescope. table: rows already in hand (replay), else the cached page.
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
		meta = {'needs_nonsidereal': bool(rate * exp / 60 > telescope.max_trail_arcsec)} if telescope.max_trail_arcsec else {}
		out.append(make_request('look',str(row['Target Name']),exps,pr,ra=ra,dec=dec,magnitude=v,rate=rate,
								visits=cfg['visits_per_night'],cadence_s=None,created=created,source='LOOK',meta=meta))
	return out
