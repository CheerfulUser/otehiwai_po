"""
Observing conditions for the dispatcher: weather against a telescope's closure limits, and the cloud along each
target's line of sight from the all-sky camera's plane maps (with the clear-time forecast when allskycloud is
installed).
"""
import json
import os
import numpy as np
from datetime import datetime, timezone


def utc_seconds(utc):
	"""
	Seconds since the Unix epoch of an ISO UTC string ('...Z' or naive).
	"""
	return datetime.fromisoformat(utc.replace('Z','+00:00')).replace(tzinfo=timezone.utc).timestamp()


def _norm_quake_reasons(raw_list,await_approval=True):
	out = []
	for r in raw_list or ():
		if not r:
			continue
		s = str(r)
		if not s.startswith('earthquake'):
			s = f'earthquake {s}'
		if await_approval and 'approval' not in s.lower():
			s = f'{s} — awaiting human check and approval'
		out.append(s)
	return out or ['earthquake regional-damage closure — awaiting human check and approval']


def quake_reasons(quake,quake_latch=None):
	"""
	Emergency seismic closure reasons from live GNS GeoNet quake_state.json and the persisted human-approval safety
	latch. Ranked ahead of every weather limit; never clears on a timer without explicit human approval.
	"""
	if isinstance(quake,dict) and quake.get('close'):
		raw = quake.get('reasons') or [quake.get('summary') or 'regional-damage closure']
		return _norm_quake_reasons(raw,await_approval=True)
	if isinstance(quake_latch,dict) and quake_latch.get('active'):
		ev = quake_latch.get('trigger_event')
		raw = quake_latch.get('reasons')
		if not raw and isinstance(ev,dict) and ev.get('magnitude') is not None:
			raw = [f"earthquake M{ev['magnitude']:.1f} {ev.get('locality','regional event')}"]
		return _norm_quake_reasons(raw,await_approval=True)
	return []


def quake_latch_from_viewer(viewer,now_s,days=14):
	"""
	Seed the human-approval seismic latch from viewer/quake_latch.json and history/<date>_quake.jsonl across the last
	days so a runner starting after an unapproved earthquake stays locked closed.
	"""
	latch = {'active': False,'trigger_utc': None,'reasons': [],'trigger_event': None,'last_approval': None}
	history = os.path.join(viewer,'history')
	for k in range(days,-1,-1):
		d = datetime.fromtimestamp(now_s - k * 86400,timezone.utc).strftime('%Y-%m-%d')
		pq = os.path.join(history,f'{d}_quake.jsonl')
		if not os.path.exists(pq):
			continue
		for line in open(pq):
			try:
				r = json.loads(line)
				st = r.get('state') or {}
				t = utc_seconds(r['t'])
			except (ValueError,KeyError):
				continue
			if t > now_s:
				continue
			latch = update_quake_latch(latch,st,now_s)
	lp = os.path.join(viewer,'quake_latch.json')
	if os.path.exists(lp):
		try:
			raw = json.load(open(lp))
			if raw.get('latched'):
				t_iso = raw.get('trigger_utc') or raw.get('latched_utc')
				if not t_iso or utc_seconds(t_iso) <= now_s:
					latch = {
						'active': True,
						'trigger_utc': t_iso,
						'reasons': list(raw.get('trigger_reasons') or []),
						'trigger_event': raw.get('trigger_event'),
						'last_approval': None
					}
		except (OSError,ValueError,KeyError):
			pass
	return latch


def update_quake_latch(latch,quake,now_s):
	"""
	Advance the runner's persisted earthquake human-approval latch given a quake_state dict. Locks on any close == True
	state; clears ONLY when close == False AND last_approval records a human approver (--by) with approved_utc at or
	after the latched trigger_utc.
	"""
	cur = dict(latch) if isinstance(latch,dict) else {'active': False,'trigger_utc': None,'reasons': [],'trigger_event': None,'last_approval': None}
	if not isinstance(quake,dict):
		return cur
	if quake.get('close'):
		t_iso = quake.get('last_trigger_utc') or quake.get('latched_utc') or quake.get('updated_utc')
		try:
			if t_iso and utc_seconds(t_iso) > now_s + 5:
				return cur
		except ValueError:
			pass
		prev_t = cur.get('trigger_utc')
		if prev_t and t_iso:
			try:
				if utc_seconds(prev_t) > utc_seconds(t_iso):
					t_iso = prev_t
			except ValueError:
				pass
		return {
			'active': True,
			'trigger_utc': t_iso,
			'reasons': list(quake.get('reasons') or cur.get('reasons') or []),
			'trigger_event': quake.get('trigger_event') or cur.get('trigger_event'),
			'last_approval': None
		}
	if cur.get('active'):
		app = quake.get('last_approval')
		if isinstance(app,dict) and str(app.get('approved_by') or '').strip() and app.get('approved_utc'):
			try:
				app_s = utc_seconds(app['approved_utc'])
				trig_s = utc_seconds(cur['trigger_utc']) if cur.get('trigger_utc') else 0.0
				if trig_s <= app_s <= now_s + 5:
					return {'active': False,'trigger_utc': None,'reasons': [],'trigger_event': None,'last_approval': app}
			except ValueError:
				pass
	return cur


def weather_open(state,closure,since=None,standdown=None,quake=None,quake_latch=None):
	"""
	Whether the seismic and weather state (quake_state, quake_latch, wind_speed_kmh, wind_gust_kmh, humidity_pct,
	rain_rate_mm_h) is inside the closure limits. Returns (open, reasons). An active regional-damage earthquake or
	unapproved post-quake safety latch closes ahead of all weather limits; rain and wind use timed stand-downs.
	"""
	since, standdown = since or {}, standdown or {}

	def stood_down(kind,what):   # a stand-down closes the telescope for its own reason, in that reason's place
		s, sd = since.get(kind), standdown.get(kind,0)
		return [f'{kind} stand-down ({s / 60:.0f} of {sd / 60:.0f} min since {what})'] if s is not None and s < sd else []

	reasons = quake_reasons(quake,quake_latch)   # highest priority: regional-damage earthquake latch, then rain, wind, humidity
	r = state.get('rain_rate_mm_h')
	if closure.get('rain') and r is None:
		reasons.append('rain_rate_mm_h missing')
	elif closure.get('rain') and r > 0:
		reasons.append(f'rain {r:.2f} mm/h')
	else:
		reasons += stood_down('rain','the rain rate fell to zero')
	wind = []
	for key in ('wind_speed_kmh','wind_gust_kmh'):
		lim = closure.get(key)
		if lim is None:
			continue
		v = state.get(key)
		if v is None:
			wind.append(f'{key} missing')
		elif v > lim:
			wind.append(f'{key} {v:.0f} > {lim}')
	reasons += wind or stood_down('wind','the wind fell under the limit')
	lim = closure.get('humidity_pct')
	if lim is not None:
		v = state.get('humidity_pct')
		if v is None:
			reasons.append('humidity_pct missing')
		elif v > lim:
			reasons.append(f'humidity_pct {v:.0f} > {lim}')
	return not reasons, reasons


def over_wind(state,closure):
	"""
	Whether the wind or gust is above (or missing for) the telescope's limits.
	"""
	for key in ('wind_speed_kmh','wind_gust_kmh'):
		lim = closure.get(key)
		if lim is not None and (state.get(key) is None or state[key] > lim):
			return True
	return False


def last_exceeded_from_history(history,now_s,closure,days=2):
	"""
	Times (s) of the last weather records with rain (rate above zero) and with wind over the limits in the site monitor
	history of the last days (UTC date files): {'rain': t or None, 'wind': t or None}.
	"""
	last = {'rain': None,'wind': None}
	for k in range(days,-1,-1):
		d = datetime.fromtimestamp(now_s - k * 86400,timezone.utc).strftime('%Y-%m-%d')
		p = os.path.join(history,f'{d}_weather.jsonl')
		if not os.path.exists(p):
			continue
		for line in open(p):
			try:
				r = json.loads(line)
				t = utc_seconds(r['t'])
			except (ValueError,KeyError):
				continue
			if t > now_s:
				continue
			if (r['state'].get('rain_rate_mm_h') or 0) > 0:
				last['rain'] = t
			if over_wind(r['state'],closure):
				last['wind'] = t
	return last


class SkyMap():
	def __init__(self,plane,zmax,utc_s,clear_min=None):
		"""
		Cloud opacity on the all-sky plane grid (row 0 north, columns east, reaching zenith distance zmax; NaN
		where unseen) at time utc_s, and optionally the forecast minutes each position stays clear.
		"""
		self.plane = plane
		self.zmax = zmax
		self.utc_s = utc_s
		self.clear_min = clear_min

	def _rc(self,alt,az):
		n = self.plane.shape[0]
		lim = np.tan(np.radians(self.zmax))
		r = np.tan(np.radians(90 - np.clip(alt,0.1,90)))
		e, nn = r * np.sin(np.radians(az)), r * np.cos(np.radians(az))
		col = np.round((e + lim) / (2 * lim) * (n - 1)).astype(int)
		row = np.round((lim - nn) / (2 * lim) * (n - 1)).astype(int)
		ok = (90 - np.asarray(alt) <= self.zmax) & (row >= 0) & (row < n) & (col >= 0) & (col < n)
		return np.clip(row,0,n - 1), np.clip(col,0,n - 1), ok

	def sample(self,alt,az,which='opacity'):
		"""
		Opacity (or forecast clear minutes) at alt, az (deg arrays); NaN outside the map.
		"""
		m = self.plane if which == 'opacity' else self.clear_min
		alt, az = np.asarray(alt,dtype=float), np.asarray(az,dtype=float)
		if m is None:
			return np.full(alt.shape,np.nan)
		row, col, ok = self._rc(alt,az)
		return np.where(ok,m[row,col],np.nan)


def decode_plane(p):
	"""
	Plane map stored as uint8 (opacity x 250, 255 unseen; allskycloud night.encode) to float with NaN.
	"""
	return np.where(p == 255,np.nan,p / 250.0)


def sky_from_planes(planes,times_s,zmax,clear=0.3):
	"""
	SkyMap of the newest plane map, with the clear-time forecast from the recent maps (oldest first) when
	allskycloud is installed and the history allows it.
	"""
	clear_min = None
	try:
		from allskycloud.motion import forecast_clear_time
		clear_min = forecast_clear_time(list(planes),np.asarray(times_s,dtype=float),clear=clear)
	except ImportError:
		pass
	return SkyMap(planes[-1],zmax,times_s[-1],clear_min)


class Conditions():
	def __init__(self,open=True,reasons=None,sky=None,weather=None,utc_s=None,aurora=None,quake=None):
		"""
		Conditions at one time: whether seismic safety and weather allow observing (and why not), the cloud map (None:
		cloud unknown), the live aurora state (None: unknown or inactive), and the live GNS GeoNet earthquake state.
		"""
		self.open = open
		self.reasons = reasons or []
		self.sky = sky
		self.weather = weather
		self.utc_s = utc_s
		self.aurora = aurora
		self.quake = quake

	def opacity(self,alt,az):
		return self.sky.sample(alt,az) if self.sky is not None else np.full(np.shape(alt),np.nan)

	def clear_minutes(self,alt,az):
		return self.sky.sample(alt,az,'clear_min') if self.sky is not None else np.full(np.shape(alt),np.nan)

	def aurora_avoid_zone(self):
		"""
		Southern sky avoidance wedge when an aurora is active: {'az_min_deg', 'az_max_deg', 'max_alt_deg', 'allow_too'},
		or None when inactive.
		"""
		a = self.aurora
		if not a:
			return None
		z = a.get('avoid_zone') or {}
		active = bool(a.get('active')) or bool(z.get('enabled'))
		max_alt = float(z.get('max_alt_deg',28.0 if active else 0.0))
		if not active or max_alt <= 0.0:
			return None
		return {
			'az_min_deg': float(z.get('az_min_deg',120.0)),
			'az_max_deg': float(z.get('az_max_deg',240.0)),
			'max_alt_deg': max_alt,
			'allow_too': bool(z.get('allow_too',True))
		}

	def aurora_illumination_at(self,alt_deg,az_deg):
		"""
		Whether an observation at topocentric (alt_deg, az_deg) may carry auroral sky emission ([O I] 557.7 / 630.0 nm
		or N2+ bands): (flagged_bool, metadata_dict_or_None). Flags any observation taken while an aurora is active
		(distinguishing exempted ToOs inside the southern wedge, southern-hemisphere targets, and scattered sky glow),
		as well as southern-sky targets (az 95-265 deg, alt <= 55 deg) during an aurora watch.
		"""
		a = self.aurora
		if not isinstance(a,dict) or alt_deg is None or az_deg is None:
			return False, None
		lvl = str(a.get('level') or 'none').lower()
		active = bool(a.get('active')) or lvl in ('active','storm')
		inten = float(a.get('intensity') or 0.0)
		noaa = a.get('noaa') or {}
		cam = a.get('camera') or {}
		cam_sig = float(cam['score_sigma']) if (cam.get('usable') and cam.get('score_sigma') is not None) else None
		watch = (lvl == 'watch') or (inten >= 0.18) or (cam_sig is not None and cam_sig >= 3.5)
		if not active and not watch:
			return False, None

		alt_f, az_f = float(alt_deg), float(az_deg) % 360.0
		zone = self.aurora_avoid_zone()
		in_wedge = bool(zone and zone['az_min_deg'] <= az_f <= zone['az_max_deg'] and alt_f < zone['max_alt_deg'])
		in_south = (95.0 <= az_f <= 265.0) and (alt_f <= 55.0)

		regime = None
		if in_wedge:
			regime = 'inside_southern_avoidance_zone'
		elif active and in_south:
			regime = 'southern_sky_active_aurora'
		elif active and (lvl == 'storm' or inten >= 0.50 or (cam_sig is not None and cam_sig >= 7.0)):
			regime = 'all_sky_geomagnetic_storm_glow'
		elif active:
			regime = 'scattered_sky_glow_active_aurora'
		elif watch and in_south:
			regime = 'southern_sky_aurora_watch'

		if regime is None:
			return False, None
		return True, {
			'level': lvl if lvl != 'none' else ('active' if active else 'watch'),
			'active': active,
			'regime': regime,
			'intensity': round(inten,3),
			'target_alt_deg': round(alt_f,1),
			'target_az_deg': round(az_f,1),
			'avoid_max_alt_deg': round(float(zone['max_alt_deg']),1) if zone else None,
			'kp': noaa.get('kp'),
			'hemi_power_south_gw': noaa.get('hemi_power_south_gw'),
			'ovation_horizon_max': noaa.get('ovation_horizon_max'),
			'camera_score_sigma': round(cam_sig,2) if cam_sig is not None else None,
			'camera_red_excess': cam.get('red_excess') if cam.get('usable') else None,
			'camera_green_excess': cam.get('green_excess') if cam.get('usable') else None,
			'updated_utc': a.get('updated_utc')
		}

	def summary(self):
		aur = {k: v for k, v in self.aurora.items() if k != 'map'} if isinstance(self.aurora,dict) else None
		qk = {k: v for k, v in self.quake.items() if k != 'recent_events'} if isinstance(self.quake,dict) else None
		return {'open': self.open,'reasons': self.reasons,'sky_utc_s': None if self.sky is None else self.sky.utc_s,
				'forecast': self.sky is not None and self.sky.clear_min is not None,'weather': self.weather,'aurora': aur,'quake': qk}


def assumed_clear():
	"""
	Conditions used to project the rest of the night: open, cloud unknown.
	"""
	return Conditions(True,['projection: open and clear assumed'])


def live_conditions(viewer,closure,now_s,weather_max_age_s=600,sky_max_age_s=300,clear=0.3,last=None,standdown=None,held=None,aurora_max_age_s=900,quake_max_age_s=300,quake_latch=None):
	"""
	Conditions from the site monitor's live files: quake_state.json (GNS GeoNet earthquake alerts), weather_state.json,
	clouds/sky_planes.npz (recent plane maps written by mjo_feeds live_clouds), and aurora_state.json (NOAA SWPC +
	all-sky camera aurora state). Weather missing or stale closes the telescope; an active GeoNet regional-damage
	earthquake trigger or unapproved post-quake safety latch closes all telescopes ahead of weather.
	"""
	held = {} if held is None else held
	try:
		q_raw = json.load(open(os.path.join(viewer,'quake_state.json')))
		utc_seconds(q_raw['updated_utc'])
		held['quake'] = q_raw
	except (OSError,ValueError,KeyError):
		pass
	quake = None
	if held.get('quake') is not None:
		q_cand = held['quake']
		q_age = now_s - utc_seconds(q_cand['updated_utc'])
		# Keep an active earthquake closure visible indefinitely even if external network drops post-quake
		if q_age <= quake_max_age_s or q_cand.get('close'):
			quake = q_cand
	try:
		a_raw = json.load(open(os.path.join(viewer,'aurora_state.json')))
		utc_seconds(a_raw['updated_utc'])
		held['aurora'] = {k: v for k, v in a_raw.items() if k != 'map'}
	except (OSError,ValueError,KeyError):
		pass
	aurora = None
	if held.get('aurora') is not None:
		if now_s - utc_seconds(held['aurora']['updated_utc']) <= aurora_max_age_s:
			aurora = held['aurora']
	since = {k: None if v is None else now_s - v for k, v in (last or {}).items()}
	q_reasons = quake_reasons(quake,quake_latch)
	try:
		w = json.load(open(os.path.join(viewer,'weather_state.json')))
		utc_seconds(w['updated_utc'])
		held['weather'] = w
	except (OSError,ValueError,KeyError):
		w = held.get('weather')
	if w is None:
		return Conditions(False,q_reasons + ['weather state unreadable'],aurora=aurora,quake=quake)
	age = now_s - utc_seconds(w['updated_utc'])
	if age > weather_max_age_s:
		return Conditions(False,q_reasons + [f'weather state {age:.0f} s old'],weather=w,aurora=aurora,quake=quake)
	ok, reasons = weather_open(w,closure,since,standdown,quake=quake,quake_latch=quake_latch)
	sky = None
	p = os.path.join(viewer,'clouds','sky_planes.npz')
	try:
		with np.load(p) as z:
			held['planes'] = ([decode_plane(x) for x in z['plane']],np.array(z['utc_s']),float(z['zmax']))
	except Exception:   # missing or mid-write: the last good maps
		pass
	if held.get('planes') is not None:
		planes, t, zmax = held['planes']
		if len(t) and now_s - t[-1] <= sky_max_age_s:
			sky = sky_from_planes(planes,t,zmax,clear)
	return Conditions(ok,reasons,sky,w,now_s,aurora=aurora,quake=quake)
