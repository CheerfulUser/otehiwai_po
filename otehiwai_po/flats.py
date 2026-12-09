"""
Twilight sky flats for telescopes that take them (telescopes.json 'sky_flats'): where to point, whether cloud rules them
out, the order of the filters, and the exposure for each flat.

Pointing: on the solar vertical (the great circle through the Sun and the zenith), zenith_offset_deg from the zenith
towards the antisolar horizon. Chromey & Hasselbacher (1996, PASP 108, 944, section 6): "The null point for twilight
flats is on the solar circle near the zenith, offset toward the antisolar horizon by 0 to 40 deg. The penalty for
misjudging the null point is around 1% per degree gradient for every 15 deg off the null."

Exposure: the twilight sky far from the horizon brightens or fades exponentially with time (Chromey & Hasselbacher 1996,
section 2, citing Rozenberg 1966 and Tyson & Gal 1993), rate R(t) = R0 exp(s t) with s > 0 at dawn and s < 0 at dusk.
An exposure of length T started when the rate is R0 collects R0 (exp(s T) - 1) / s; the exposure reaching a target
level solves that for T. R0 and s are measured from the flats already taken (each flat's level over its exposure gives
the mean rate at its mid-time; two or more give s), so the exposures follow the sky as it changes.
"""
import numpy as np


def sun_altaz(telescope,mjd):
	"""The Sun's altitude and azimuth (deg) at the site."""
	from astropy.coordinates import AltAz, get_sun
	from astropy.time import Time
	t = Time(mjd,format='mjd')
	s = get_sun(t).transform_to(AltAz(obstime=t,location=telescope.location))
	return float(s.alt.deg), float(s.az.deg)


def pointing(telescope,mjd,zenith_offset_deg):
	"""
	Where to point a flat: altitude 90 - zenith_offset_deg on the antisolar side of the solar vertical. Returns
	{'alt_deg', 'az_deg', 'ra_deg', 'dec_deg'} (ICRS at mjd).
	"""
	from astropy.coordinates import AltAz, SkyCoord
	from astropy.time import Time
	import astropy.units as u
	_, saz = sun_altaz(telescope,mjd)
	alt, az = 90.0 - float(zenith_offset_deg), (saz + 180.0) % 360.0
	t = Time(mjd,format='mjd')
	c = SkyCoord(alt=alt * u.deg,az=az * u.deg,frame=AltAz(obstime=t,location=telescope.location)).icrs
	return {'alt_deg': alt,'az_deg': az,'ra_deg': float(c.ra.deg),'dec_deg': float(c.dec.deg)}


def cloud_map(viewer,clear):
	"""The newest all-sky cloud map (clouds/sky_planes.npz) as (sky with .sample(alt, az), map time s), or (None, None)."""
	import os
	from .conditions import decode_plane, sky_from_planes
	p = os.path.join(viewer,'clouds','sky_planes.npz')
	if not os.path.exists(p):
		return None, None
	z = np.load(p)
	if not len(z['utc_s']):
		return None, None
	return sky_from_planes([decode_plane(x) for x in z['plane']],z['utc_s'],float(z['zmax']),clear), float(z['utc_s'][-1])


def cloud_at(viewer,alt,az,clear):
	"""
	Opacity at (alt, az) on the newest all-sky cloud map (clouds/sky_planes.npz), whatever its age: the camera maps cloud
	only at night, so in twilight the last map of the night is the best evidence. Returns (opacity or None, map time s).
	"""
	sky, t_map = cloud_map(viewer,clear)
	if sky is None:
		return None, None
	op = float(sky.sample(np.array([alt]),np.array([az]))[0])
	return (op if np.isfinite(op) else None), t_map


def filter_order(filters,records=None):
	"""
	The filters in the order to flat: highest priority first. records ({filter: {'age_days', 'noise'}}, from the master
	flat records when they exist) put the oldest and noisiest masters first: each filter ranks by the sum of its age rank
	and its noise rank, a filter without a master first of all. Without records the night's order is kept.
	"""
	if not records:
		return list(filters)
	def rank(key):
		vals = sorted({(records.get(f) or {}).get(key) for f in filters if (records.get(f) or {}).get(key) is not None})
		return {f: (vals.index(records[f][key]) if (records.get(f) or {}).get(key) is not None else len(vals)) for f in filters}
	age, noise = rank('age_days'), rank('noise')
	return sorted(filters,key=lambda f: -(age[f] + noise[f]))


def sky_rate(flats):
	"""
	The sky rate now from the flats taken: flats as [{'mid_s', 'exptime_s', 'level_adu'}] (level above bias), oldest
	first. Returns (rate at the last flat's mid-time in ADU/s, s in 1/s) or (rate, None) from a single flat.
	"""
	pts = [(f['mid_s'],f['level_adu'] / f['exptime_s']) for f in flats if f.get('exptime_s') and f.get('level_adu') and f['level_adu'] > 0]
	if not pts:
		return None, None
	if len(pts) == 1:
		return pts[0][1], None
	t, r = np.array(pts[-4:]).T   # the latest few: the rate's change is smooth over minutes
	s, c = np.polyfit(t - t[-1],np.log(r),1)
	return float(np.exp(c)), float(s)


def exposure(rate,s,target_adu,dt_s=0.0,min_s=None,max_s=None,ladder=None):
	"""
	The exposure (s) reaching target_adu above bias starting dt_s after the rate was measured: solves
	target = R (exp(s T) - 1) / s with R = rate exp(s dt), then rounds down to the telescope's standard exposure times
	(ladder) so the flats need no darks beyond those times; rounding down keeps the level between target / (ladder step)
	and target, never over it. Returns (T, why) with why None, 'min' (the sky too bright: T below min_s) or 'max' (too
	faint: T above max_s, or the fading sky never reaches the target).
	"""
	r = rate * (np.exp(s * dt_s) if s else 1.0)
	if s is None or abs(s) < 1e-9:
		t = target_adu / r
	else:
		arg = 1 + s * target_adu / r
		if arg <= 0:
			return (max_s, 'max')
		t = np.log(arg) / s
	if min_s is not None and t < min_s:
		return float(min_s), 'min'
	if max_s is not None and t > max_s:
		return float(max_s), 'max'
	if ladder:
		below = [x for x in ladder if x <= t + 1e-9 and (min_s is None or x >= min_s)]
		if not below:
			return float(min_s if min_s is not None else min(ladder)), 'min'
		t = max(below)
	return float(t), None


def model_fit(model,band,twilight):
	"""The twilight sky model's fit for a filter (model: data/<sky_flats model> 'model') from the twilight named (sky_flats
	model_twilight per phase: dusk follows the dawn fit on the B&C). Returns the fit dict or None."""
	return (model.get(band) or {}).get(twilight)


def model_rate(fit,sun_alt,dalt_dt):
	"""
	The sky rate (ADU/s per pixel above bias) from a fit at the Sun altitude sun_alt (deg), and its logarithmic change
	s (1/s) with the Sun moving dalt_dt deg/s: log10(rate) = c2 alt^2 + c1 alt + c0.
	"""
	lg = fit['c2'] * sun_alt ** 2 + fit['c1'] * sun_alt + fit['c0']
	return 10 ** lg, np.log(10) * (2 * fit['c2'] * sun_alt + fit['c1']) * dalt_dt


def capacity(filters,per_filter,start_s,end_s,sky,target_adu,min_s,max_s,ladder,readout_s,change,step_s=10.0):
	"""
	How many flats fit in a twilight window, filter change and readout included. filters: highest priority first;
	per_filter: {filter: flats still wanted}; start_s, end_s: the window (s); sky(filter, t) -> (rate, s) the sky then;
	max_s: {filter: longest exposure}; change(f0, f1): s to change filter. A filter can be flatted while its exposure to target_adu (flats.exposure on the
	ladder) lies between min_s and its max_s. Filters are taken whole, the one whose usable time ends first first
	(earliest deadline); each filter in priority order gets the most flats that still leave every higher-priority
	filter its allocation. Returns {'sequence': [{'filter', 'count', 'start_s', 'end_s', 'exptimes_s'}],
	'usable': {filter: [first s, last s] or None}, 'count': {filter: flats that fit}}.
	"""
	grid = np.arange(start_s,end_s + step_s,step_s)
	usable = {}
	for f in filters:
		ok = [t for t in grid if exposure(*sky(f,t),target_adu,min_s=min_s,max_s=max_s[f],ladder=ladder)[1] is None]
		usable[f] = [float(ok[0]),float(ok[-1])] if ok else None

	def run(want):
		t, cur, seq = float(start_s), None, []
		left = {f: n for f, n in want.items() if n > 0 and usable[f]}
		while left:
			now = [f for f in left if usable[f][0] <= t <= usable[f][1]]
			later = [f for f in left if usable[f][0] > t]
			if not now and not later:
				break
			if not now:
				t = min(usable[f][0] for f in later)
				continue
			f = min(now,key=lambda x: (usable[x][1],filters.index(x)))
			if f != cur and cur is not None:
				t += change(cur,f)
			cur, t0, ts = f, t, []
			while left[f] > 0:
				e, why = exposure(*sky(f,t),target_adu,min_s=min_s,max_s=max_s[f],ladder=ladder)
				if why or t + e > end_s:
					break
				ts.append(e)
				t += e + readout_s
				left[f] -= 1
			if ts:
				seq.append({'filter': f,'count': len(ts),'start_s': t0,'end_s': t,'exptimes_s': ts})
			del left[f]   # done, or its usable time is over
		got = {}
		for x in seq:
			got[x['filter']] = got.get(x['filter'],0) + x['count']
		return seq, got

	give = {}
	for f in filters:
		for k in range(int(per_filter.get(f,0)),-1,-1):
			trial = {**give,f: k}
			_, got = run(trial)
			if all(got.get(x,0) >= n for x, n in trial.items()):
				give[f] = k
				break
	seq, got = run(give)
	return {'sequence': seq,'usable': usable,'count': {f: got.get(f,0) for f in filters}}


def best_pointing(telescope,mjd,viewer,clear,nominal_deg,range_deg,step_deg,map_after_mjd):
	"""
	The flat field on the solar vertical (antisolar side): the nominal zenith offset unless tonight's latest cloud map
	(newer than map_after_mjd) has cloud there (opacity at or above clear), then the clear offset nearest the nominal
	among range_deg in steps of step_deg. Without a map of tonight, or where the map does not cover the sky, the nominal
	offset. Returns (pointing with 'zenith_offset_deg', its opacity or None, map time s or None, [{'zenith_offset_deg',
	'opacity'}] per offset tried, cloudy: True when every offset the map covers is cloudy).
	"""
	from astropy.time import Time
	offs = sorted(np.arange(range_deg[0],range_deg[1] + 1e-9,step_deg),key=lambda o: (abs(o - nominal_deg),o))
	sky, t_map = cloud_map(viewer,clear)
	tried = []
	for o in offs:
		pt = pointing(telescope,mjd,o)
		op = float(sky.sample(np.array([pt['alt_deg']]),np.array([pt['az_deg']]))[0]) if sky is not None else np.nan
		tried.append((float(o),op if np.isfinite(op) else None))
	tonight = t_map is not None and Time(t_map,format='unix').mjd >= map_after_mjd
	seen = [(o,op) for o, op in tried if op is not None] if tonight else []
	clear_ok = [(o,op) for o, op in seen if op < clear]
	o, op = clear_ok[0] if clear_ok else (float(nominal_deg),dict(seen).get(float(nominal_deg)))
	pt = pointing(telescope,mjd,o)
	pt['zenith_offset_deg'] = o
	return pt, op, (t_map if tonight else None), [{'zenith_offset_deg': o,'opacity': p} for o, p in sorted(tried)] if tonight else [], bool(seen) and not clear_ok
