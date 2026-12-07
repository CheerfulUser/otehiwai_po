"""
Replay of a night with recorded conditions: the all-sky camera's plane maps of the night (allskycloud archive
output, opacity.npz and opacity.csv) and the weather record (site monitor history, <UTC date>_weather.jsonl).
A scheduler runs through the night as it would live; every exposure is then judged against what happened: good if
the weather was inside the closure limits and the target's line of sight was clear (opacity under clear_opacity)
at mid-exposure; unknown (counted good, and tallied) when no camera frame is within sky_max_age_s.
Three schedulers on the same requests and truth: run_dynamic (the dispatcher, deciding live), and run_plan on a fixed
plan made at the start of the night (the dispatcher's projection, or the original astroplan PriorityScheduler).
"""
import json
import os
import numpy as np
import pandas as pd
from .conditions import Conditions, decode_plane, sky_from_planes, weather_open
from .dispatch import DAY


class ArchiveSky():
	def __init__(self,night_dir,max_age_s=300,history=6,clear=0.3):
		"""
		Plane maps of one archive night, with their UTC times (from opacity.csv by frame name).
		"""
		z = np.load(os.path.join(night_dir,'opacity.npz'))
		o = pd.read_csv(os.path.join(night_dir,'opacity.csv'),usecols=['utc','frame'])
		utc = dict(zip(o.frame,o.utc))
		t = np.array([pd.Timestamp(utc[f],tz='UTC').timestamp() for f in z['frames']])
		k = np.argsort(t)
		self.t = t[k]
		self.planes = z['plane'][k]
		self.zmax = float(z['zmax'])
		self.max_age_s, self.history, self.clear = max_age_s, history, clear
		self._sky = {}

	def index(self,t_s):
		k = int(np.searchsorted(self.t,t_s,side='right')) - 1
		return k if k >= 0 and t_s - self.t[k] <= self.max_age_s else None

	def sky(self,t_s):
		"""
		The SkyMap the live feed would have had at t_s (newest frame at most max_age_s old, with its forecast), or
		None.
		"""
		k = self.index(t_s)
		if k is None:
			return None
		if k not in self._sky:
			j = max(0,k - self.history + 1)
			self._sky = {k: sky_from_planes([decode_plane(p) for p in self.planes[j:k + 1]],self.t[j:k + 1],self.zmax,self.clear)}
		return self._sky[k]

	def opacity(self,t_s,alt,az):
		"""
		Opacity at alt, az from the frame nearest t_s (within max_age_s either side); NaN if none.
		"""
		if not len(self.t):
			return np.nan
		k = int(np.argmin(np.abs(self.t - t_s)))
		if abs(self.t[k] - t_s) > self.max_age_s:
			return np.nan
		from .conditions import SkyMap
		return float(SkyMap(decode_plane(self.planes[k]),self.zmax,self.t[k]).sample(np.array([alt]),np.array([az]))[0])


class WeatherRecord():
	def __init__(self,history_dir,dates,max_age_s=600):
		"""
		Weather states of the given UTC dates from the site monitor history.
		"""
		rows = []
		for d in dates:
			p = os.path.join(history_dir,f'{d}_weather.jsonl')
			if os.path.exists(p):
				for line in open(p):
					r = json.loads(line)
					rows.append((pd.Timestamp(r['t']).timestamp(),r['state']))
		rows.sort(key=lambda x: x[0])
		self.t = np.array([r[0] for r in rows])
		self.states = [r[1] for r in rows]
		self.max_age_s = max_age_s

	def state(self,t_s):
		k = int(np.searchsorted(self.t,t_s,side='right')) - 1
		return self.states[k] if k >= 0 and t_s - self.t[k] <= self.max_age_s else None

	def since(self,t_s,closure):
		"""
		Seconds since the last record at or before t_s with rain, and with wind over the limits: {'rain', 'wind'}.
		"""
		from .conditions import over_wind
		if not hasattr(self,'_ex'):
			self._ex = {'rain': self.t[[(s.get('rain_rate_mm_h') or 0) > 0 for s in self.states]] if len(self.t) else np.array([]),
						'wind': self.t[[over_wind(s,closure) for s in self.states]] if len(self.t) else np.array([])}
		out = {}
		for k, tt in self._ex.items():
			j = int(np.searchsorted(tt,t_s,side='right')) - 1
			out[k] = t_s - tt[j] if j >= 0 else None
		return out


def mjd_s(mjd):
	return (mjd - 40587.0) * DAY


class Truth():
	def __init__(self,sky,weather,closure,clear=0.3,standdown=None):
		self.sky, self.weather, self.closure, self.clear, self.standdown = sky, weather, closure, clear, standdown or {}

	def conditions(self,mjd):
		"""
		What the dispatcher would have seen at mjd.
		"""
		t = mjd_s(mjd)
		w = self.weather.state(t)
		if w is None:
			return Conditions(False,['no weather record'],utc_s=t)
		ok, why = weather_open(w,self.closure,self.weather.since(t,self.closure),self.standdown)
		return Conditions(ok,why,self.sky.sky(t),None,t)

	def closed_at(self,mjd0,mjd1):
		"""
		The first minute in [mjd0, mjd1) at which the weather is outside the closure limits (the dome closes and the
		exposure in progress is lost), or None.
		"""
		t = mjd0
		while t < mjd1:
			w = self.weather.state(mjd_s(t))
			if w is None or not weather_open(w,self.closure)[0]:
				return t
			t += 60.0 / DAY
		return None

	def exposure(self,mjd,alt,az):
		"""
		(good, unknown) for an exposure centred at mjd on alt, az.
		"""
		t = mjd_s(mjd)
		w = self.weather.state(t)
		if w is None or not weather_open(w,self.closure)[0]:
			return False, False
		op = self.sky.opacity(t,alt,az)
		if not np.isfinite(op):
			return True, True
		return op < self.clear, False


def _exposures(d,blk,t,m1,truth,stop=None):
	"""
	Runs a block's exposures from t; stop(t) may end it early (returns a decision). Returns (t, n_done, n_good,
	n_unknown, stop decision).
	"""
	n = g = unk = 0
	for f, exp in blk['exposures']:
		if t + (exp + d.tel.readout_s) / DAY > m1:
			return t, n, g, unk, {'action': 'abort','reason': 'night ended'}
		if stop is not None:
			s = stop(t)
			if s is not None:
				return t, n, g, unk, s
		shut = truth.closed_at(t,t + exp / DAY)
		if shut is not None:  # weather closes the dome during the exposure: it is lost
			return shut, n, g, unk, {'action': 'close','reason': 'weather closed during the exposure'}
		mid = t + 0.5 * exp / DAY
		i = d.grid.index(mid)
		ok, u = truth.exposure(mid,d.alt[blk['i'],i],d.az[blk['i'],i])
		g += ok
		unk += u
		n += 1
		t += (exp + d.tel.readout_s) / DAY
	return t, n, g, unk, None


def _book(d,blk,start,t,n,g,unk,why,out):
	r = d.requests[blk['i']]
	before = d.done.get(r['id'],0)
	cov_before = {c: d.done.get(c,0) for c in blk.get('covers',[])}
	d.record(blk,t,n,'done' if why is None else 'aborted',n_good=g)
	out.append({'id': r['id'],'name': r['name'],'programme': r['programme'],'priority': int(r['priority']),
				'created_mjd': r.get('created'),'start_mjd': start,'first_exp_mjd': start + blk['overhead_s'] / DAY,'end_mjd': t,
				'n_exp': n,'n_good': g,'n_unknown': unk,'n_planned': len(blk['exposures']),
				'good_open_s': float(sum(e[1] for e in blk['exposures'][:n]) * (g / n if n else 0)),
				'complete': d.done.get(r['id'],0) > before,'stopped': why and (why.get('reason') or why['action']),
				'covers': blk.get('covers',[]),'covers_completed': [c for c in cov_before if d.done.get(c,0) > cov_before[c]]})


def run_dynamic(d,truth,m0,m1):
	"""
	The dispatcher through the night: decides whenever idle, checks for cloud, closure and interrupts before every
	exposure. Returns the list of blocks run.
	"""
	out = []
	t = m0
	pending = None
	while t < m1:
		if pending is None:
			dec = d.decide(t,truth.conditions(t))
			if dec['action'] != 'start':
				t += d.step_s / DAY
				continue
			pending = dec
		blk, pending = pending, None
		start = t
		t += blk['overhead_s'] / DAY
		def stop(tt,blk=blk):
			s = d.decide(tt,truth.conditions(tt),blk)
			return None if s['action'] == 'continue' else s
		t, n, g, unk, why = _exposures(d,blk,t,m1,truth,stop)
		_book(d,blk,start,t,n,g,unk,why,out)
		if n == 0 and t <= start:   # nothing ran and no time passed: wait a step before deciding again
			t = start + d.step_s / DAY
		if why is not None and why['action'] == 'interrupt':
			pending = dict(why,start_mjd=t)
	return out


def run_plan(d,plan,truth,m1):
	"""
	A fixed plan ([(request index, start mjd, exposures)], made before the night) executed as planned: each block at
	its planned time (or when the previous ends), no aborts, no re-planning.
	"""
	out = []
	t = -np.inf
	for i, start, exps in plan:
		t = max(t,start)
		if t >= m1:
			break
		blk = {'i': i,'exposures': exps,'overhead_s': 0.0,'alt': float(d.alt[i,d.grid.index(t)]),'az': float(d.az[i,d.grid.index(t)]),'start_mjd': t}
		s0 = t
		t, n, g, unk, why = _exposures(d,blk,t,m1,truth)
		_book(d,blk,s0,t,n,g,unk,why,out)
	return out


def projection_plan(d,m0):
	"""
	The dispatcher's own projection at the start of the night as a fixed plan.
	"""
	from .request import exposure_list
	ids = [r['id'] for r in d.requests]
	return [(ids.index(b['id']),b['start_mjd'],exposure_list(d.requests[ids.index(b['id'])])) for b in d.project(m0)]


def astroplan_plan(d,m0,m1,legacy_dir):
	"""
	The original scheduler's plan: astroplan PriorityScheduler with SchedulerMTJOHN's MOA transitioner and constraints
	(airmass 2.5, civil twilight, Moon 30 deg, plus the telescope's altitude limit) on the requests known at m0, one
	block per request and filter. Returns the plan and the compute time (s).
	"""
	import sys
	import time
	import warnings
	warnings.filterwarnings('ignore')
	sys.path.insert(0,legacy_dir)
	from SchedulerMTJOHN import MOA_transitioner
	from astroplan import Observer, ObservingBlock, FixedTarget
	from astroplan.constraints import AtNightConstraint, AirmassConstraint, MoonSeparationConstraint, AltitudeConstraint
	from astroplan.scheduling import PriorityScheduler, Schedule
	from astropy.time import Time
	from astropy.coordinates import SkyCoord
	import astropy.units as u
	from .request import positions
	tel = d.tel
	blocks = []
	for i, r in enumerate(d.requests):
		if (r.get('created') or -np.inf) > m0:
			continue
		ra, dec = positions(r,[0.5 * (m0 + m1)])
		tg = FixedTarget(SkyCoord(ra[0] * u.deg,dec[0] * u.deg),name=str(i))
		for e in r['exposures']:
			blocks.append(ObservingBlock.from_exposures(tg,max(r['priority'],1),e['exptime'] * u.s,e['count'],tel.readout_s * u.s,
														configuration={'filter': e['filter']}))
	cons = [AirmassConstraint(max=tel.max_airmass,boolean_constraint=False),AtNightConstraint.twilight_civil(),
			MoonSeparationConstraint(min=tel.min_moon_deg * u.deg),AltitudeConstraint(min=tel.min_alt_deg * u.deg)]
	t = time.perf_counter()
	s = Schedule(Time(m0,format='mjd'),Time(m1,format='mjd'))
	PriorityScheduler(constraints=cons,observer=Observer(location=tel.location),transitioner=MOA_transitioner(),time_resolution=60 * u.s)(blocks,s)
	dt = time.perf_counter() - t
	plan = []
	for sl in s.slots:
		if hasattr(sl.block,'target'):
			i = int(sl.block.target.name)
			f = sl.block.configuration['filter']
			e = [x for x in d.requests[i]['exposures'] if x['filter'] == f][0]
			plan.append((i,sl.start.mjd,[(f,float(e['exptime']))] * int(e['count'])))
	return plan, dt
