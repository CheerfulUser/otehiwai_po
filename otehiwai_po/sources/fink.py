"""
Fink broker (Rubin/LSST alerts): polls the Fink LSST API for the configured tags since the last poll, keeps every
alert in a local store, and makes one request per object alerted in the last new_days (its newest position and
magnitude). Alerts become requests at their alert time plus latency_s, so a replay sees them when they arrived.
A Kafka stream client (fink-client, credentials from Fink) can write alerts into the same store.
Stars are left out (cfg 'exclude'): objects Fink's CATS classifier puts in a stellar class (21, periodic: RR Lyrae,
eclipsing binaries ...) and objects whose Gaia DR3 counterpart has a significant parallax; an object with a
spectroscopic type in TNS is always kept.
"""
import json
import os
import numpy as np
from astropy.time import Time
from ..request import make_request
from ..exptime import exposures, bands_for, snr_for
from .cache import get_json

COLUMNS = ('r:diaObjectId,r:ra,r:dec,r:psfFlux,r:band,r:midpointMjdTai,f:clf_cats_class,f:clf_cats_score,'
		   'f:xm_gaiadr3_Plx,f:xm_gaiadr3_e_Plx,f:xm_tns_fullname,f:xm_tns_type')
STORE = 'fink_alerts_v2'   # v2: with Fink's classification and cross-match columns


def store_path(cache_dir):
	return os.path.join(cache_dir,f'{STORE}.jsonl')


def _num(x):
	try:
		v = float(x)
		return v if v == v else None
	except (TypeError,ValueError):
		return None


def star_reason(a,ex):
	"""Why alert a looks stellar under the exclusion settings ex, or None: 'cats <class>' or 'gaia parallax'."""
	if str(a.get('f:xm_tns_type') or 'nan') not in ('nan','None',''):
		return None   # spectroscopically typed in TNS: kept
	c = _num(a.get('f:clf_cats_class'))
	if c is not None and int(c) in ex.get('cats_classes',[]):
		return f'cats {int(c)}'
	p, e = _num(a.get('f:xm_gaiadr3_Plx')),_num(a.get('f:xm_gaiadr3_e_Plx'))
	if ex.get('gaia_parallax_snr') and p is not None and e and p / e > ex['gaia_parallax_snr']:
		return 'gaia parallax'
	return None


def poll(cfg,cache_dir,now_mjd,n=20000):
	"""
	Fetches the alerts of each tag since the last poll (or new_days ago) if poll_s has passed; appends new ones to
	the store. Returns the number added.
	"""
	os.makedirs(cache_dir,exist_ok=True)
	sp = os.path.join(cache_dir,f'{STORE}_poll.json')
	st = json.load(open(sp)) if os.path.exists(sp) else {}
	if now_mjd - st.get('last_mjd',-np.inf) < cfg['poll_s'] / 86400.0:
		return 0
	since = Time(st.get('last_mjd',now_mjd - cfg['new_days']),format='mjd').iso[:10]
	seen = {(a['r:diaObjectId'],a['r:midpointMjdTai']) for a in load(cache_dir)}
	added = 0
	with open(store_path(cache_dir),'a') as f:
		for tag in cfg['tags']:
			for a in get_json(cfg['api'],{'tag': tag,'n': n,'startdate': since,'columns': COLUMNS},timeout=300):
				key = (a['r:diaObjectId'],a['r:midpointMjdTai'])
				if key not in seen:
					seen.add(key)
					f.write(json.dumps(dict(a,tag=tag)) + '\n')
					added += 1
	json.dump({'last_mjd': now_mjd},open(sp,'w'))
	return added


def load(cache_dir):
	p = store_path(cache_dir)
	return [json.loads(l) for l in open(p)] if os.path.exists(p) else []


def requests(telescope,cfg,cache_dir,night_mjd0,night_mjd1,alerts=None):
	"""
	One request per object with an alert from new_days before the night to its end; created at its first alert in
	that span plus latency_s (objects already alerted before the night exist from the start).
	"""
	alerts = alerts if alerts is not None else load(cache_dir)
	obj = {}
	for a in alerts:
		t = a['r:midpointMjdTai']
		if night_mjd0 - cfg['new_days'] <= t < night_mjd1:
			o = obj.setdefault(a['r:diaObjectId'],{'first': t,'latest': a})
			o['first'] = min(o['first'],t)
			if t >= o['latest']['r:midpointMjdTai'] and t < night_mjd0:
				o['latest'] = a
	out = []
	ex = cfg.get('exclude') or {}
	skipped = {}
	for k, o in obj.items():
		a = o['latest']
		why = star_reason(a,ex)
		if why:
			skipped[why] = skipped.get(why,0) + 1
			continue
		f = a.get('r:psfFlux')
		mag = float(31.4 - 2.5 * np.log10(f)) if f and f > 0 else None  # AB from nJy
		exps = exposures(telescope,bands_for(cfg,telescope),mag,snr_for(cfg,telescope),count=cfg['count'],depth_mag=cfg['depth_mag'])
		created = max(o['first'] + cfg['latency_s'] / 86400.0,night_mjd0 - 1)
		out.append(make_request('fink',f'LSST {k}',exps,cfg['priority'],ra=a['r:ra'],dec=a['r:dec'],magnitude=mag,
								too=cfg['too'],created=created,source='Fink',
								meta={'tag': a.get('tag'),'cats_class': _num(a.get('f:clf_cats_class')),'cats_score': _num(a.get('f:clf_cats_score')),
									  'tns': a.get('f:xm_tns_fullname'),'tns_type': a.get('f:xm_tns_type')}))
	if skipped:
		print(f'fink: {len(out)} objects kept, stars left out: {skipped}',flush=True)
	return out
