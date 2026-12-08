"""
Observation requests: one target, its exposures and its limits, from any programme (LOOK, NEOCP, Fink, inbox).
"""
import numpy as np

REQUIRED = ('id','programme','name','exposures','priority')


def make_request(programme,name,exposures,priority,ra=None,dec=None,track=None,too=False,magnitude=None,rate=None,
				 visits=1,cadence_s=None,windows=None,created=None,source=None,meta=None,**limits):
	"""
	A request dict. Fixed target: ra, dec (deg, ICRS). Moving target: track = {'mjd': [...], 'ra': [...], 'dec': [...]}.
	exposures: list of {'filter', 'exptime', 'count'}. priority: lower first; 0 marks a target of opportunity that
	may interrupt. windows: list of [start, end] as mjd or ISO UTC times (default the whole night); or limits
	nights=['YYYY-MM-DD', ...]: observable only in those nights (dusk to dawn, set by the Dispatcher for its
	telescope). created: mjd before which the request does
	not exist (alerts in replay). limits: per-request min_alt_deg, max_airmass, min_moon_deg, sun_max_alt_deg.
	"""
	r = {'id': f'{programme}:{name}','programme': programme,'name': name,'exposures': exposures,
		 'priority': int(priority),'too': bool(too),'magnitude': magnitude,'rate': rate,'visits': int(visits),
		 'cadence_s': cadence_s,'windows': windows,'created': created,'source': source,'meta': meta or {}}
	if track is not None:
		r['track'] = {k: [float(v) for v in track[k]] for k in ('mjd','ra','dec')}
	else:
		r['ra'], r['dec'] = float(ra), float(dec)
	r.update({k: v for k, v in limits.items() if v is not None})
	return r


def check(r):
	"""
	Raises ValueError if a request is missing a required field or has no position.
	"""
	miss = [k for k in REQUIRED if k not in r]
	if miss:
		raise ValueError(f'request missing {miss}')
	if 'track' not in r and ('ra' not in r or 'dec' not in r):
		raise ValueError(f"request {r['id']} has no position")
	for e in r['exposures']:
		if not {'filter','exptime','count'} <= set(e):
			raise ValueError(f"request {r['id']} exposure needs filter, exptime, count")
	if r.get('windows'):
		r['windows'] = [[as_mjd(a),as_mjd(b)] for a, b in r['windows']]
	return r


def as_mjd(t):
	"""mjd from an mjd number or an ISO UTC time string."""
	if isinstance(t,str):
		from astropy.time import Time
		return float(Time(t,scale='utc').mjd)
	return float(t)


def duration(r,telescope,start_filter=None):
	"""
	Seconds from the first exposure to the end of the last readout, with filter changes inside the block.
	"""
	t, f = 0.0, start_filter
	for i, e in enumerate(r['exposures']):
		if i:
			t += telescope.filter_time(f,e['filter'])
		f = e['filter']
		t += e['count'] * (e['exptime'] + telescope.readout_s)
	return t


def exposure_list(r):
	"""
	The block's exposures one by one: list of (filter, exptime).
	"""
	return [(e['filter'],float(e['exptime'])) for e in r['exposures'] for _ in range(int(e['count']))]


def open_time(r):
	return float(sum(e['count'] * e['exptime'] for e in r['exposures']))


def positions(r,mjd):
	"""
	ICRS ra, dec (deg) of a request at the times mjd (array): fixed, or interpolated along its track (held at the
	ends; RA unwrapped).
	"""
	mjd = np.asarray(mjd,dtype=float)
	if 'track' not in r:
		return np.full(mjd.shape,r['ra']), np.full(mjd.shape,r['dec'])
	tr = r['track']
	ra = np.degrees(np.unwrap(np.radians(tr['ra'])))
	return np.interp(mjd,tr['mjd'],ra) % 360.0, np.interp(mjd,tr['mjd'],tr['dec'])


def exposure_times(r,telescope):
	"""
	Seconds from the start of the block to the end of each exposure's readout (with filter changes), as an array of
	len(exposures) + 1 starting at 0; the time left after p exposures is t[-1] - t[p].
	"""
	t, f, out = 0.0, None, [0.0]
	for filt, exp in exposure_list(r):
		t += telescope.filter_time(f,filt) + exp + telescope.readout_s
		f = filt
		out.append(t)
	return np.array(out)
