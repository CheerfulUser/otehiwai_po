"""
NEA alerts from the MPC NEO Confirmation Page (the tabular list, the normal NEO data stream): every object listed,
optionally above a digest2 score, at V up to max_mag and seen within max_not_seen_days, becomes a target-of-opportunity
request (priority 0, interrupts) from the time it was added or updated on the list. Pointing: the listed position
(RA to 0.1 min, Dec to 1 arcmin; enough for a field of a degree or more), or a JPL Scout ephemeris from the site with
ephemeris 'scout'. Exposures from the detector model at the programme's target S/N on the listed V (exptime.plan),
within the telescope's exposure limits, filling block_s; flagged as needing tracking at the object's rate, which the
list does not give.
Each fetch of the list is kept (cache_dir/neocp_history/<UTC>.json) as a record for replays.
"""
import json
import os
import re
import numpy as np
from astropy.time import Time
from astropy.coordinates import Angle
import astropy.units as u
from ..request import make_request
from ..exptime import exposures, bands_for, snr_for
from .cache import cached, get_json

SCOUT_URL = 'https://ssd-api.jpl.nasa.gov/scout.api'
MONTHS = {m: i + 1 for i, m in enumerate(['Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep','Oct','Nov','Dec'])}


def fetch_neocp(url):
	"""
	The NEOCP tabular list as row dicts (spacer rows dropped).
	"""
	import pandas as pd
	t = pd.read_html(url)[0]
	t = t[t['Temp Desig'].notna()]
	return json.loads(t.to_json(orient='records'))


def parse_row(r):
	"""
	Position (deg), V, digest2 score, days not seen and the time (mjd) the object was added or updated.
	"""
	ra = Angle(str(r['R.A.']).replace(' ','h') + 'm').deg
	sd = str(r['Decl.'])
	dec = Angle(sd.replace(' ','d',1) + 'm',unit=u.deg).deg
	year = int(str(r['Discovery']).split()[0])
	m = re.search(r'(\w{3})\.?\s+([\d.]+)\s*UT',str(r.get('Updated') or ''))
	when = None
	if m and m.group(1) in MONTHS:
		day = float(m.group(2))
		when = Time(f'{year}-{MONTHS[m.group(1)]:02d}-01T00:00:00',scale='utc').mjd + day - 1
	num = lambda k: float(r[k]) if r.get(k) is not None and str(r[k]) != 'nan' else np.nan  # noqa: E731
	return {'name': r['Temp Desig'],'ra': ra,'dec': dec,'V': num('V'),'score': num('Score'),'not_seen': num('Not Seen/dys'),
			'nobs': num('NObs'),'arc': num('Arc'),'H': num('H'),'updated_mjd': when,'updated': r.get('Updated')}


def keep(o,cfg):
	if not np.isfinite(o['V']) or o['V'] > cfg['max_mag']:
		return False
	if cfg.get('min_score') is not None and not (o['score'] >= cfg['min_score']):
		return False
	if cfg.get('max_not_seen_days') is not None and np.isfinite(o['not_seen']) and o['not_seen'] > cfg['max_not_seen_days']:
		return False
	return True


def fetch_ephemeris(name,mpc_code,mjd0,mjd1,step='10m'):
	"""
	Scout ephemeris of one object from the site: {'mjd', 'ra', 'dec'} (deg), or None.
	"""
	q = (f'{SCOUT_URL}?tdes={name}&obs-code={mpc_code}&eph-start={Time(mjd0,format="mjd").isot[:19]}'
		 f'&eph-stop={Time(mjd1,format="mjd").isot[:19]}&eph-step={step}')
	e = get_json(q)
	out = {'mjd': [],'ra': [],'dec': []}
	for row in e.get('eph') or []:
		m = row.get('median',row)
		try:
			out['mjd'].append(Time(str(row['time']).replace(' ','T')).mjd)
			out['ra'].append(Angle(str(m['ra']),unit=u.hourangle).deg if ':' in str(m['ra']) else float(m['ra']))
			out['dec'].append(Angle(str(m['dec']),unit=u.deg).deg)
		except (KeyError,ValueError):
			return None
	return out if len(out['mjd']) >= 2 else None


def archive(rows,cache_dir,now_mjd):
	d = os.path.join(cache_dir,'neocp_history')
	os.makedirs(d,exist_ok=True)
	p = os.path.join(d,Time(now_mjd,format='mjd').isot[:16].replace(':','') + 'Z.json')
	if not os.path.exists(p):
		json.dump(rows,open(p,'w'))


def requests(telescope,cfg,cache_dir,night_mjd0,night_mjd1,now_mjd=None,rows=None):
	"""
	NEOCP requests for the rest of the night. rows: list rows already in hand (replays), else the cached list.
	"""
	t0 = max(night_mjd0,now_mjd or night_mjd0)
	if rows is None:
		rows = cached(cache_dir,'neocp',cfg['poll_s'],lambda: fetch_neocp(cfg['list_url']))
		archive(rows,cache_dir,now_mjd or t0)
	out = []
	for r in rows:
		try:
			o = parse_row(r)
		except (ValueError,KeyError,IndexError):
			continue
		if not keep(o,cfg):
			continue
		track = None
		if cfg.get('ephemeris') == 'scout':
			track = cached(cache_dir,f"scout_eph_{o['name']}",cfg['poll_s'],lambda: fetch_ephemeris(o['name'],telescope.mpc_code,t0,night_mjd1) or {}) or None
		exps = exposures(telescope,bands_for(cfg,telescope),o['V'],snr_for(cfg,telescope),block_s=cfg['block_s'],rate=o.get('rate'))
		pos = dict(track=track) if track else dict(ra=o['ra'],dec=o['dec'])
		created = o['updated_mjd'] if o['updated_mjd'] is not None else None
		out.append(make_request('neo',o['name'],exps,cfg['priority'],
								too=cfg['too'],magnitude=o['V'],created=created,windows=[[t0,night_mjd1]],source='MPC NEOCP',
								meta={k: o[k] for k in ('score','not_seen','nobs','arc','H','updated')} | {'needs_nonsidereal': True},**pos))
	return out


def main():
	"""
	Fetch the NEOCP list once and archive it (for cron every 10 min): python -m otehiwai_po.sources.neo --archive <dir>
	"""
	import argparse
	from ..observatory import load_config
	ap = argparse.ArgumentParser()
	ap.add_argument('--archive',required=True)
	a = ap.parse_args()
	cfg = load_config('programmes.json')['programmes']['neo']
	now = Time.now().mjd
	rows = fetch_neocp(cfg['list_url'])
	archive(rows,a.archive,now)
	print(Time(now,format='mjd').isot[:19] + 'Z',len(rows),'objects',flush=True)


if __name__ == '__main__':
	main()
