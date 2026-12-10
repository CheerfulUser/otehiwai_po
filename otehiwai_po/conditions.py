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


def weather_open(state,closure,since=None,standdown=None):
	"""
	Whether the weather state (wind_speed_kmh, wind_gust_kmh, humidity_pct, rain_rate_mm_h) is inside the closure
	limits. Returns (open, reasons). A limit whose value is missing closes the telescope. Stand-downs: since
	{'rain': s, 'wind': s} (seconds since the rain rate last read above zero, and since the wind or gust last read above
	its limit; None when not on record) and standdown {'rain': s, 'wind': s} keep the telescope closed after the limit
	is back within range, each listed as its own reason in that reason's place (rain, wind, humidity).
	"""
	since, standdown = since or {}, standdown or {}

	def stood_down(kind,what):   # a stand-down closes the telescope for its own reason, in that reason's place
		s, sd = since.get(kind), standdown.get(kind,0)
		return [f'{kind} stand-down ({s / 60:.0f} of {sd / 60:.0f} min since {what})'] if s is not None and s < sd else []

	reasons = []   # in closure priority: rain, then wind, then humidity (cloud, the lowest, is judged per target)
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
	def __init__(self,open=True,reasons=None,sky=None,weather=None,utc_s=None):
		"""
		Conditions at one time: whether the weather allows observing (and why not), and the cloud map (None:
		cloud unknown).
		"""
		self.open = open
		self.reasons = reasons or []
		self.sky = sky
		self.weather = weather
		self.utc_s = utc_s

	def opacity(self,alt,az):
		return self.sky.sample(alt,az) if self.sky is not None else np.full(np.shape(alt),np.nan)

	def clear_minutes(self,alt,az):
		return self.sky.sample(alt,az,'clear_min') if self.sky is not None else np.full(np.shape(alt),np.nan)

	def summary(self):
		return {'open': self.open,'reasons': self.reasons,'sky_utc_s': None if self.sky is None else self.sky.utc_s,
				'forecast': self.sky is not None and self.sky.clear_min is not None,'weather': self.weather}


def assumed_clear():
	"""
	Conditions used to project the rest of the night: open, cloud unknown.
	"""
	return Conditions(True,['projection: open and clear assumed'])


def live_conditions(viewer,closure,now_s,weather_max_age_s=600,sky_max_age_s=300,clear=0.3,last=None,standdown=None,held=None):
	"""
	Conditions from the site monitor's live files: weather_state.json and clouds/sky_planes.npz (recent plane
	maps written by mjo_feeds live_clouds). Weather missing or stale closes the telescope. last: {'rain', 'wind'} times
	(s) the limits were last exceeded, for the stand-downs in standdown. held: a dict kept by the caller with the last
	good read of each file ('weather', 'planes'); a file that is momentarily missing or mid-write is taken from it, so
	an unstable feed never reads as no weather; its age still comes from its own time stamp.
	"""
	held = {} if held is None else held
	try:
		w = json.load(open(os.path.join(viewer,'weather_state.json')))
		utc_seconds(w['updated_utc'])
		held['weather'] = w
	except (OSError,ValueError,KeyError):
		w = held.get('weather')
	if w is None:
		return Conditions(False,['weather state unreadable'])
	age = now_s - utc_seconds(w['updated_utc'])
	if age > weather_max_age_s:
		return Conditions(False,[f'weather state {age:.0f} s old'],weather=w)
	since = {k: None if v is None else now_s - v for k, v in (last or {}).items()}
	ok, reasons = weather_open(w,closure,since,standdown)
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
	return Conditions(ok,reasons,sky,w,now_s)
