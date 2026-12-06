"""
LOOK project comets (LCO NEOexchange LOOK page): the active list with the original scheduler's magnitude, declination
and name priorities, exposures from the telescope's detector model (exptime.py) at the programme's target S/N, or
the original exposure-time relation without one, capped by trailing, one visit per night.
Comets move slowly (rates of order 1 "/min, a few arcmin in a night), so each is placed at the page's position.
"""
import numpy as np
from astropy.coordinates import SkyCoord
import astropy.units as u
from ..request import make_request
from ..utilly import rough_exptime
from .cache import cached

LOOK_URL = 'https://neoexchange.lco.global/lookproject/'
ALLOWED_EXPTIME = [20,30,60,120,300]  # look_targets.round_look_exposures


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
		if telescope.exptime_s:   # the telescope's standard exposure (MOA: 300 s for depth)
			exp = int(telescope.exptime_s)
		else:
			# measured detector model where there is one (B&C), else the original relation; the longest over the
			# programme's filters so every band reaches the target S/N
			model = [telescope.exptime(v,cfg['snr'],f) for f in cfg['filters']]
			want = max(m for m in model if m is not None) if any(m is not None for m in model) else rough_exptime(v)
			exp = min(want,float(telescope.max_exptime(rate)),300)
			exp = int(ALLOWED_EXPTIME[int(np.argmin(np.abs(np.array(ALLOWED_EXPTIME) - exp)))])
		count = max(1,int(priority_time(pr) / (exp + telescope.readout_s)))
		exps = [{'filter': f,'exptime': exp,'count': count} for f in cfg['filters']]
		meta = {'needs_nonsidereal': bool(rate * exp / 60 > telescope.max_trail_arcsec)} if telescope.max_trail_arcsec else {}
		out.append(make_request('look',str(row['Target Name']),exps,pr,ra=ra,dec=dec,magnitude=v,rate=rate,
								visits=cfg['visits_per_night'],cadence_s=None,created=created,source='LOOK',meta=meta))
	return out
