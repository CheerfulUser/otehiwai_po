"""
Catalogued near-Earth asteroids that need follow-up, from NEOfixer (Catalina Sky Survey, University of Arizona), which
scores every NEO by the value of new astrometry for planetary defence against the telescope time it costs.

The list is the one for the telescope's own MPC code (474), not the geocentric one (site 500): the geocentric list holds
every NEO whether or not it can be seen from here, and its positions are for the centre of the Earth, which for a close
object is far outside the B&C's field (2026 XT4 on 2026-12-14: 34 to 91 arcmin).

What NEOfixer says itself about its targets, and what is done here:
	list positions and magnitudes are each for the time that object scores highest, not for now: they are used only to
		choose objects; pointing, rate, magnitude and uncertainty come from the object's topocentric ephemeris at the time
	its 1-sigma uncertainty can be too small (unc_factor, from a comparison with JPL Horizons)
	high scores go to hard targets too, a wide search included: 3 sigma must fit the detector (as sources/neo.py) and the
		target S/N must be reached on this telescope, otherwise the object is not offered to it
	objects on the NEO Confirmation Page are unconfirmed, may be badly linked, and may orbit the Earth: they are left to
		sources/neo.py and never taken from here
	geocentric objects (satellites, debris), probable non-NEOs, comets and orbits with large residuals are dropped
	scores change through the night as others observe: the list is read again every poll_s, and a list older than
		max_age_s (NEOfixer or the network down) gives no requests
They are ordinary requests: they never interrupt, and nothing is reported back to NEOfixer.
"""
import numpy as np
from astropy.time import Time
from ..request import make_request
from ..exptime import exposures, bands_for, snr_for
from .cache import cached, get_json
from .neo import fits_detector, track_rate

API = 'https://neofixerapi.arizona.edu'
JD0 = 2400000.5


def result(url):
	"""The result of an API call, or ValueError with its message (errors come as JSON too)."""
	r = get_json(url,timeout=20)
	if r.get('result') is None:
		raise ValueError((r.get('error') or {}).get('message','no result from NEOfixer'))
	return r['result']


def fetch_targets(site,cfg):
	"""The site's list, best first: {'mjd' (when NEOfixer made it), 'targets': [...]}."""
	r = result(f"{API}/targets/?site={site}&vmag-faint={cfg['max_mag']}&score-min={cfg['min_score']}&neocp=0")
	return {'mjd': r['generated']['jd'] - JD0,'targets': [r['objects'][i] for i in r['ids']]}


def fetch_ephemeris(site,packed):
	"""Topocentric ephemeris: {'mjd', 'ra', 'dec' (deg), 'V', 'unc' (1 sigma, arcmin), 'fetched_mjd'}."""
	from urllib.parse import quote
	start = Time.now().jd - 0.03   # two steps (15 min each) back: 'now' would begin at the next step
	r = result(f'{API}/ephem/?site={site}&object={quote(packed)}&time-start={start:.6f}')
	if str(r.get('obscode')) != str(site) or r.get('packed') != packed:
		raise ValueError(f"asked for {packed} from {site}, got {r.get('packed')} from {r.get('obscode')}")
	e = [x for x in r['entries'] if x['JD'] <= r['entries'][0]['JD'] + 2]   # the fortnight beyond is not needed
	out = {k: [float(x[q]) for x in e] for k, q in (('ra','RA'),('dec','Dec'),('V','mag'))}
	return dict(out,mjd=[x['JD'] - JD0 for x in e],unc=[float(x['sigPos']) / 60.0 for x in e],fetched_mjd=Time.now().mjd)


def rejected(o,cfg):
	"""Why a listed object is not taken, or None."""
	if o.get('neocp') is not False:
		return 'on the confirmation page'
	if (o.get('geo') or 0) > cfg['max_geocentric_pct']:
		return 'may orbit the Earth'
	if (o.get('neo') or 0) < cfg['min_neo_pct']:
		return 'may not be an NEO'
	if o.get('comet'):
		return 'comet'
	if o.get('residual') is None or o['residual'] > cfg['max_residual_arcsec']:
		return 'orbit fits its observations badly'
	if o.get('score') is None or o['score'] < cfg['min_score']:
		return 'low score'
	if o.get('vmag') is None or o['vmag'] > cfg['max_mag']:
		return 'too faint'
	return None


def requests(telescope,cfg,cache_dir,night_mjd0,night_mjd1,now_mjd=None):
	"""Requests for the rest of the night, best score first, from the max_targets best objects."""
	site, now = telescope.mpc_code, now_mjd or Time.now().mjd
	t0 = max(night_mjd0,now)
	max_age = cfg['max_age_s'] / 86400.0
	lst = cached(cache_dir,f'neofixer_{site}',cfg['poll_s'],lambda: fetch_targets(site,cfg))
	if now - lst['mjd'] > max_age:
		print(f"neofixer: list {(now - lst['mjd']) * 24:.1f} h old, not used",flush=True)
		return []
	out, down = [], []
	good = [o for o in lst['targets'] if rejected(o,cfg) is None]

	def fetch(packed):
		if down:   # one failure: the rest use their cached copy, so a service that hangs cannot hold up the pool
			raise ConnectionError('NEOfixer not answering')
		try:
			return fetch_ephemeris(site,packed)
		except Exception as e:
			down.append(e)
			raise

	for o in sorted(good,key=lambda o: -o['score'])[:cfg['max_targets']]:   # the same objects for every telescope
		packed = o['packed']
		name = o.get('provisional') or o.get('number') or packed
		try:
			e = cached(cache_dir,'neofixer_eph_' + packed.encode().hex(),cfg['ephemeris_poll_s'],lambda: fetch(packed))   # hex: ~0ZSe and ~0Zse are different objects
		except Exception as err:
			print(f'neofixer {name}: no ephemeris ({type(err).__name__}: {err}), not used',flush=True)
			continue
		end = t0 + (cfg['block_s'] + cfg['unc_lookahead_s']) / 86400.0
		if now - e['fetched_mjd'] > max_age or len(e['mjd']) < 2 or e['mjd'][0] > t0 or e['mjd'][-1] < night_mjd1:
			print(f'neofixer {name}: ephemeris old or not covering the night, not used',flush=True)
			continue
		unc3 = 3 * cfg['unc_factor'] * float(max(np.interp([t0,end],e['mjd'],e['unc'])))
		mag = float(max(np.interp([t0,end],e['mjd'],e['V'])))
		if mag > cfg['max_mag'] or not fits_detector(telescope,unc3):
			continue
		track = {k: e[k] for k in ('mjd','ra','dec')}
		rate = track_rate(track,t0)
		exps = exposures(telescope,bands_for(cfg,telescope),mag,snr_for(cfg,telescope),block_s=cfg['block_s'],rate=rate)
		if any(x['snr'] is not None and x['snr'] < x['snr_target'] - 1e-6 for x in exps):
			continue   # too faint or too fast for this telescope
		out.append(make_request('neofixer',str(name),exps,cfg['priority'],too=False,magnitude=mag,rate=rate,track=track,
								windows=[[t0,night_mjd1]],source=f'NEOfixer (site {site})',
								meta={'packed': packed,'score': o['score'],'neofixer_priority': o.get('priority'),'not_seen': o.get('obs last'),
									  'nobs': o.get('obs num'),'arc': o.get('arc len'),'H': o.get('h'),'moid_au': o.get('moid'),'residual_arcsec': o['residual'],
									  'needs_nonsidereal': bool(telescope.nonsidereal_tracking),'rate_arcsec_min': rate,'unc3_arcmin': unc3}))
	return out
