"""
NEA alerts from the MPC NEO Confirmation Page (the tabular list, the normal NEO data stream): every object listed,
optionally above a digest2 score, at V up to max_mag and seen within max_not_seen_days, becomes a target-of-opportunity
request (priority 0, interrupts) from the time it was added or updated on the list. Pointing: the listed position
(RA to 0.1 min, Dec to 1 arcmin; enough for a field of a degree or more), or a JPL Scout ephemeris from the site with
ephemeris 'scout'. Exposures from the detector model at the programme's target S/N on the listed V (exptime.plan),
within the telescope's exposure limits, filling block_s; flagged as needing tracking at the object's rate, which the
list does not give.
Position uncertainty (uncertainty 'scout'): JPL Scout's plane-of-sky 1-sigma uncertainty of each object, now and one day
ahead, interpolated to the time a block started now would end and the next rebuild of the pool (now + block_s +
unc_lookahead_s); the object is offered to a telescope only if its 3-sigma error region then falls within the detector
with the telescope's field margin to spare. As the uncertainty grows, the next rebuild takes the object off a telescope
it no longer fits (the B&C), so allocation moves it to the other (MOA), and drops it when it fits neither (3 sigma <= half the side of the field - field_margin_deg,
the field taken as a square of fov_deg2). Objects Scout does not list go only to the telescopes in unknown_unc_telescopes.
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
	e = get_json(q,timeout=30)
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


def fetch_scout_unc():
	"""Scout's uncertainty per object: {name: {'unc', 'unc_p1' (arcmin, 1 sigma, now and one day later), 'mjd' (of 'now')}}."""
	out = {}
	for r in get_json(SCOUT_URL).get('data') or []:
		try:
			out[r['objectName']] = {'unc': float(r['unc']),'unc_p1': float(r['uncP1']),'mjd': Time(str(r['tEphem']).replace(' ','T')).mjd}
		except (KeyError,TypeError,ValueError):
			continue
	return out


def unc_at(u,mjd):
	"""1-sigma uncertainty (arcmin) at mjd, linear between Scout's now and one day later (never below now)."""
	return max(u['unc'],u['unc'] + (u['unc_p1'] - u['unc']) * (mjd - u['mjd']))


def fits_detector(telescope,unc3_arcmin):
	"""The 3-sigma error region (radius, arcmin) falls within the detector with the field margin to spare."""
	if not telescope.fov_deg2:
		return True
	room = 60.0 * (0.5 * np.sqrt(telescope.fov_deg2) - (telescope.field_margin_deg or 0.0))
	return unc3_arcmin <= room


def archive(rows,cache_dir,now_mjd):
	d = os.path.join(cache_dir,'neocp_history')
	os.makedirs(d,exist_ok=True)
	p = os.path.join(d,Time(now_mjd,format='mjd').isot[:16].replace(':','') + 'Z.json')
	if not os.path.exists(p):
		json.dump(rows,open(p,'w'))


def track_rate(track,mjd):
	"""Sky rate ("/min) of a moving target at mjd from its ephemeris track ({'mjd', 'ra', 'dec'}), or None."""
	m = np.asarray(track.get('mjd',[]),float)
	if len(m) < 2:
		return None
	i = int(np.clip(np.searchsorted(m,mjd),1,len(m) - 1))
	ra0, ra1, d0, d1 = track['ra'][i - 1],track['ra'][i],track['dec'][i - 1],track['dec'][i]
	dra = ((ra1 - ra0 + 180) % 360 - 180) * np.cos(np.radians((d0 + d1) / 2))
	return float(np.hypot(dra,d1 - d0) * 3600 / ((m[i] - m[i - 1]) * 1440))


def requests(telescope,cfg,cache_dir,night_mjd0,night_mjd1,now_mjd=None,rows=None):
	"""
	NEOCP requests for the rest of the night. rows: list rows already in hand (replays), else the cached list.
	"""
	t0 = max(night_mjd0,now_mjd or night_mjd0)
	if rows is None:
		rows = cached(cache_dir,'neocp',cfg['poll_s'],lambda: fetch_neocp(cfg['list_url']))
		archive(rows,cache_dir,now_mjd or t0)
	scout = None
	if cfg.get('uncertainty') == 'scout':
		scout = cached(cache_dir,'scout_unc',cfg['poll_s'],fetch_scout_unc) or {}
	out = []
	for r in rows:
		try:
			o = parse_row(r)
		except (ValueError,KeyError,IndexError):
			continue
		if not keep(o,cfg):
			continue
		unc3 = None
		if scout is not None:   # the 3-sigma error region at the end of the night must fit this telescope's detector
			u = scout.get(o['name'])
			if u is None:
				if telescope.name not in cfg.get('unknown_unc_telescopes',[]):
					continue
			else:
				when = max(now_mjd or night_mjd0,night_mjd0) + (cfg['block_s'] + cfg.get('unc_lookahead_s',300)) / 86400.0
				unc3 = 3 * unc_at(u,when)
				if not fits_detector(telescope,unc3):
					continue
		track = None
		if cfg.get('ephemeris') == 'scout':
			try:   # one object's ephemeris failing (Scout slow or down) leaves it at its listed position, not the whole list out
				track = cached(cache_dir,f"scout_eph_{o['name']}",cfg.get('ephemeris_poll_s',cfg['poll_s']),lambda: fetch_ephemeris(o['name'],telescope.mpc_code,t0,night_mjd1) or {}) or None
			except Exception as e:
				print(f"neo {o['name']}: no Scout ephemeris ({type(e).__name__}: {e}); at the listed position",flush=True)
				track = None
		rate = track_rate(track,t0) if track else o.get('rate')   # the NEOCP list gives none: the Scout track's
		exps = exposures(telescope,bands_for(cfg,telescope),o['V'],snr_for(cfg,telescope),block_s=cfg['block_s'],rate=rate)
		longest = max((e['exptime'] for e in exps),default=0)
		nonsid = bool(rate and telescope.nonsidereal_tracking and rate * longest / 60 > telescope.max_trail())
		pos = dict(track=track) if track else dict(ra=o['ra'],dec=o['dec'])
		created = o['updated_mjd'] if o['updated_mjd'] is not None else None
		out.append(make_request('neo',o['name'],exps,cfg['priority'],
								too=cfg['too'],magnitude=o['V'],created=created,windows=[[t0,night_mjd1]],source='MPC NEOCP',
								meta={k: o[k] for k in ('score','not_seen','nobs','arc','H','updated')} | {'needs_nonsidereal': nonsid,'rate_arcsec_min': rate,'unc3_arcmin': unc3},
								rate=rate,**pos))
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
