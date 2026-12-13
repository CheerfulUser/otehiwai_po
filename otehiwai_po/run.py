"""
Live dispatch (stage 2, the server at MJO): every `every` seconds reads the request pool, the live weather and
cloud (conditions.live_conditions) and the telescope's exposure results (otehiwai_po.results), decides, and writes the
night's schedule <out>/<telescope>/<date>_<telescope>_schedule.json (the decision, the block, the conditions and the
projected rest of the night; date the local date of the start of the night) and appends each decision to
<work>/<date>_<telescope>_decisions.jsonl. Runner state is in <work>/state_<telescope>.json.
The output is advice: nothing here commands a telescope. An executor reports progress in executor_<telescope>.json
({'id', 'status': 'running'|'done'|'aborted', 'n_exp', 'utc'}); without one a started block is taken as done at its
planned end (advisory mode).
Run: python -m otehiwai_po.run --telescope moa --pool <dir>/pool_moa.json --viewer <site monitor dir> --out <dir>
"""
import argparse
import json
import os
import time
from astropy.time import Time
from .observatory import Telescope, load_config
from .conditions import Conditions, live_conditions, utc_seconds, last_exceeded_from_history, over_wind, quake_latch_from_viewer, update_quake_latch
from .dispatch import Dispatcher, DAY
from .history import History
from .results import read_new, obs_path
from .links import links
from .request import positions
from .observatory import separation
from .satellites import load_viewer_catalog
import numpy as np
from datetime import datetime, timezone


def standdowns(cfg):
	return {'rain': cfg.get('rain_standdown_s',0),'wind': cfg.get('wind_standdown_s',0)}


def iso(mjd):
	return Time(mjd,format='mjd').isot[:19] + 'Z'


# cloud extinctions (mag) at which each target's exposures are tabulated by the exposure time calculator
# (Dispatcher.cloud_plan), so the site can show the exposure under the cloud at the target's current position
CLOUD_GRID_MAG = (0.0,0.25,0.5,0.75,1.0,1.5,2.0)


def sexagesimal(ra,dec):
	"""RA as hh:mm:ss.s and Dec as +dd:mm:ss."""
	from astropy.coordinates import Angle
	import astropy.units as un
	return (Angle(ra,un.deg).to_string(un.hour,sep=':',precision=1,pad=True),
			Angle(dec,un.deg).to_string(sep=':',precision=0,alwayssign=True,pad=True))


def closure_reason(r):
	"""A scheduler closure reason as its kind: earthquake, rain, wind, humidity, no weather data, cloud or aurora (stand-downs count as their reason)."""
	r = str(r)
	return ('earthquake' if r.startswith('earthquake') else 'rain' if r.startswith('rain') else 'wind' if r.startswith('wind')
			else 'humidity' if r.startswith('humidity') else 'no weather data' if r.startswith('weather state')
			else 'cloud' if r.startswith('cloud') else 'aurora' if r.startswith('aurora') else r)


def weather_stop(d):
	"""Whether a decision is a stop for the weather or sky: a closure, or idle or an abort because of cloud or aurora."""
	r = d.get('reason')
	return d.get('action') == 'close' or (d.get('action') in ('idle','abort') and isinstance(r,str) and (r.startswith('cloud') or r.startswith('aurora')))


def closures(path):
	"""
	Tonight's stops for the weather from the decision log: [{'start_utc', 'end_utc', 'reasons', 'ongoing'}], one per
	run of closures and of idles or aborts because of cloud or aurora (weather_stop), ending at the first other decision
	(ongoing: the latest decision is one). Reasons in closure priority (rain, wind, humidity, no weather data, cloud, aurora).
	"""
	order = ('earthquake','rain','wind','humidity','no weather data','cloud','aurora')
	spans, cur = [], None
	try:
		lines = open(path).read().splitlines()
	except OSError:
		return []
	for line in lines:
		try:
			d = json.loads(line)
		except ValueError:
			continue
		if weather_stop(d):
			if cur is None:
				cur = {'start_utc': d['utc'],'reasons': []}
			cur['end_utc'] = d['utc']
			for r in (d.get('reason') if isinstance(d.get('reason'),list) else [d.get('reason')]):
				k = closure_reason(r)
				if r and k not in cur['reasons']:
					cur['reasons'].append(k)
		elif cur is not None:
			cur['end_utc'] = d['utc']
			spans.append(dict(cur,ongoing=False))
			cur = None
	if cur is not None:
		spans.append(dict(cur,ongoing=True))
	for c in spans:
		c['reasons'].sort(key=lambda k: order.index(k) if k in order else len(order))
	return spans


def write_json(path,obj):
	"""The runner's own files: a new file renamed into place, so a crash never leaves half a file."""
	json.dump(obj,open(path + '.tmp','w'),indent=1)
	os.replace(path + '.tmp',path)


def update_json(path,obj):
	"""
	A published file (the schedule) updated in place: the same file is overwritten from the start and cut to the new
	length, so it never disappears for readers on other machines (a rename swaps the file under a network mount, which
	can read as missing or stale there). A read during the few ms of the write can see a mix of old and new: it fails
	to parse, and the reader reads again.
	"""
	data = json.dumps(obj,indent=1).encode()
	fd = os.open(path,os.O_WRONLY | os.O_CREAT,0o644)
	try:
		k = 0
		while k < len(data):
			k += os.pwrite(fd,data[k:],k)
		os.ftruncate(fd,len(data))
	finally:
		os.close(fd)


class Runner():
	def __init__(self,telescope,pool_path,viewer,out,history=None,results=None,work=None,source=None):
		self.tel = Telescope(telescope)
		self.cfg = load_config('programmes.json')
		self.pool_path, self.viewer, self.out = pool_path, viewer, out
		os.makedirs(out,exist_ok=True)
		self.work = work or os.path.dirname(os.path.abspath(pool_path))   # state, decision log, executor file
		# the stream: the telescope's own reports ('real') or its simulation's ('sim'), each scheduled by its own runner;
		# a simulated stream keeps its state, decisions, schedule and observing record apart from the real one
		self.source = source
		self.tag = f'{self.tel.name}_sim' if source == 'sim' else self.tel.name
		# weather protocols: always on for the real stream; the simulated stream follows dispatch sim_weather_warnings
		self.weather_warnings = not (source == 'sim' and self.cfg['dispatch'].get('sim_weather_warnings',True) is False)
		self.state_path = os.path.join(self.work,f'state_{self.tag}.json')
		self.history_path = history or os.path.join(out,'history.jsonl')   # observing record, shared by the telescopes
		if source == 'sim':
			root, ext = os.path.splitext(self.history_path)
			self.history_path = f'{root}_sim{ext}'
		# exposure results the telescope writes (otehiwai_po.results): <results>/<telescope>/<date>_<telescope>_obs.json
		self.results_root = results or os.path.join(self.work,'observation')
		self.seen_results = set()
		self.loose = {}          # reports of queued blocks other than the running one, by block id, until the block is booked
		self.tel_state = None    # the telescope's live status this step (telemetry), or None
		self.cur_results = []    # results reported for the running block
		self.cur_samples = []    # the conditions on the running block at each step (alt, cloud on target, weather, Moon)
		self.exp_log = []        # tonight's reported exposures
		self.dsp = None
		self.pool_mjd = None
		self.date = None
		self.held = {}           # the last good read of each live file (weather, cloud maps, telemetry): an unstable feed keeps it
		self.current = None
		self.last = None
		self.quake_latch = None  # persisted human-approval seismic lock; never resets across night boundaries without staff sign-off
		self.prev_order = None   # request ids of the previous step's block and queue, in order
		self.jumped = {}         # alert or target-of-opportunity request id -> when it jumped the queue
		self.calib = None        # tonight's darks: {'spent_s': {set id: s calibrating on it}, 'active', 'last_mjd'}
		self.flats = None        # tonight's sky flats once decided: {'dusk'|'dawn': {'status': 'skipped'|'done', 'why'}}
		self.dome = {'state': 'closed','moving': None}   # the dome as advised (or as the telescope's status reports it)

	def update_last(self,now_s):
		"""
		Update the persisted human-approval earthquake latch and when rain or wind over the limits was last seen.
		"""
		if self.last is None:
			self.last = last_exceeded_from_history(os.path.join(self.viewer,'history'),now_s,self.tel.closure)
		if self.quake_latch is None:
			self.quake_latch = quake_latch_from_viewer(self.viewer,now_s)
		try:
			ql = json.load(open(os.path.join(self.viewer,'quake_latch.json')))
			if ql.get('latched'):
				t_iso = ql.get('trigger_utc') or ql.get('latched_utc')
				if not t_iso or utc_seconds(t_iso) <= now_s + 5:
					self.quake_latch = {
						'active': True,
						'trigger_utc': t_iso,
						'reasons': list(ql.get('trigger_reasons') or []),
						'trigger_event': ql.get('trigger_event'),
						'last_approval': None
					}
		except (OSError,ValueError,KeyError):
			pass
		try:
			q = json.load(open(os.path.join(self.viewer,'quake_state.json')))
			self.quake_latch = update_quake_latch(self.quake_latch,q,now_s)
		except (OSError,ValueError,KeyError):
			pass
		try:
			w = json.load(open(os.path.join(self.viewer,'weather_state.json')))
			t = utc_seconds(w['updated_utc'])
		except (OSError,ValueError,KeyError):   # missing or mid-write: nothing new
			return
		if (w.get('rain_rate_mm_h') or 0) > 0:
			self.last['rain'] = max(self.last.get('rain') or 0,t)
		if over_wind(w,self.tel.closure):
			self.last['wind'] = max(self.last.get('wind') or 0,t)

	def load(self):
		"""
		(Re)builds the dispatcher when the pool changes or a new night starts; keeps tonight's progress.
		"""
		try:
			p = json.load(open(self.pool_path))
		except (OSError,ValueError) as e:   # missing or mid-write: keep the dispatcher there is (none yet: try next step)
			if self.dsp is None:
				raise
			print(f'pool {self.pool_path} not read: {e}',flush=True)
			return
		if self.dsp is not None and p['built_mjd'] == self.pool_mjd and p['date'] == self.date:
			return
		m0, m1 = p['night_mjd']
		if self.dsp is None or p['date'] != self.date:
			self.dsp = Dispatcher(self.tel,p['requests'],m0,m1,self.cfg,history=History(self.history_path),
								  sat_catalog=load_viewer_catalog(self.viewer))
			self.restore(p['date'])
		else:
			reqs = list(p['requests'])
			if self.current is not None and self.current['id'] not in {r['id'] for r in reqs}:
				prev = next((r for r in self.dsp.requests if r['id'] == self.current['id']),None)
				if prev is not None:
					reqs.append(prev)
			self.dsp.set_requests(reqs)
			if self.current is not None:
				ids = [r['id'] for r in self.dsp.requests]
				self.current['i'] = ids.index(self.current['id']) if self.current['id'] in ids else None
				if self.current['i'] is None:
					self.current = None
		self.pool_mjd, self.date = p['built_mjd'], p['date']

	def restore(self,date):
		if not os.path.exists(self.state_path):
			return
		s = json.load(open(self.state_path))
		# An unapproved earthquake safety latch persists across night boundaries until human inspection and approval
		if isinstance(s.get('quake_latch'),dict) and s['quake_latch'].get('active'):
			self.quake_latch = s['quake_latch']
		if s.get('date') != date:
			return
		d = self.dsp
		d.done, d.last, d.used, d.log = s['done'],s['last'],s['used'],s['log']
		d.progress = s.get('progress',{})
		self.cur_results, self.exp_log = s.get('cur_results',[]), s.get('exp_log',[])
		self.cur_samples = s.get('cur_samples',[])
		self.calib = s.get('calib')
		self.flats = s.get('flats')
		if self.flats and 'status' in self.flats:   # state from before dusk flats: it was the dawn's
			self.flats = {'dawn': self.flats}
		self.dome = s.get('dome') or self.dome
		self.seen_results = set(s.get('seen_results',[]))
		self.loose = s.get('loose_results',{})
		d.update_remaining()
		d.pointing, d.filter = tuple(s['pointing']), s['filter']
		self.current = s.get('current')
		self.last = s.get('last_exceeded')
		if s.get('quake_latch') is not None:
			self.quake_latch = s['quake_latch']
		if self.current is not None:
			ids = [r['id'] for r in d.requests]
			self.current['i'] = ids.index(self.current['id']) if self.current['id'] in ids else None
			if self.current['i'] is None:
				self.current = None

	def save(self):
		d = self.dsp
		write_json(self.state_path,{'date': self.date,'done': d.done,'progress': d.progress,'last': d.last,'used': d.used,'log': d.log,
									'pointing': list(d.pointing),'filter': d.filter,'current': self.current,
									'last_exceeded': self.last,'quake_latch': self.quake_latch,'cur_results': self.cur_results,'cur_samples': self.cur_samples,'calib': self.calib,'flats': self.flats,'dome': self.dome,'exp_log': self.exp_log,
									'seen_results': sorted(self.seen_results),'loose_results': self.loose})

	def sample(self,mjd,cond):
		"""The conditions on the running block now, kept for the block's record: the target's altitude, azimuth and airmass,
		the cloud extinction on it, the weather, the Moon's distance and the Sun's altitude."""
		c, d = self.current, self.dsp
		if c is None or c.get('i') is None:
			return
		try:
			k = d.grid.index(mjd)
			alt, az = float(d.alt[c['i'],k]), float(d.az[c['i'],k])
		except (IndexError,ValueError):
			return
		from .observatory import separation
		op = cond.opacity(np.array([alt]),np.array([az]))
		ext = float(d.extinction_scale(op)[0][0]) if np.isfinite(op[0]) else None
		aur_flag, aur_info = cond.aurora_illumination_at(alt,az) if hasattr(cond,'aurora_illumination_at') else (False,None)
		if aur_flag:
			prev = c.get('aurora_illumination') or {}
			c['possible_aurora_illumination'] = True
			if not prev or (aur_info.get('intensity') or 0) >= (prev.get('intensity') or 0):
				c['aurora_illumination'] = aur_info
		w = cond.weather or {}
		g = d.grid
		self.cur_samples.append({'utc': iso(mjd),'alt_deg': round(alt,1),'az_deg': round(az,1),
								 'airmass': round(1 / max(np.sin(np.radians(alt)),0.05),2) if alt > 0 else None,
								 'cloud_ext_mag': None if ext is None else round(ext,2),'wind_kmh': w.get('wind_speed_kmh'),
								 'gust_kmh': w.get('wind_gust_kmh'),'humidity_pct': w.get('humidity_pct'),'temperature_c': w.get('temperature_c'),
								 'moon_sep_deg': round(float(separation(alt,az,g.moon_alt[k],g.moon_az[k])),0) if g.moon_alt[k] > 0 else None,
								 'sun_alt_deg': round(float(g.sun_alt[k]),1),
								 'aurora_level': (cond.aurora or {}).get('level') if (cond.aurora or {}).get('active') else None,
								 'possible_aurora_illumination': bool(aur_flag)})

	def finish(self,reason=None):
		"""The block just booked (the last entry of tonight's log) with what the page shows of it: its position and setup,
		the exposures planned and reported, the conditions sampled while it ran, and why it stopped if it failed."""
		c, d = self.current, self.dsp
		if not d.log or c is None:
			return
		e = d.log[-1]
		su = self.describe(c['i'],c['start_mjd']) if c.get('i') is not None else {}
		e.update({k: su.get(k) for k in ('ra_deg','dec_deg','moving','programme_id','magnitude','too')})
		e.update(exposures=c.get('exposures'),results=list(self.cur_results),samples=list(self.cur_samples),reason=reason,
				 start_utc=iso(e['start_mjd']),end_utc=iso(e['end_mjd']))
		self.cur_samples = []

	def dark_times(self,queue=None):
		"""The exposure times (s) of tonight's successful observations, which need darks: every good exposure counts,
		whether or not its block finished. A block with good exposures gives the times the telescope reported for them,
		or without reports its first n_good planned exposures; a block booked done without a count, all it took."""
		d, out, done = self.dsp, set(), set()
		for e in d.log:
			ex = e.get('exposures') or []
			ng = e.get('n_good',0) or 0
			if ng > 0 or e.get('status') == 'done':
				done.add(e['id'])
				out |= {float(x[1]) for x in ex[:ng if ng > 0 else e.get('n_exp',0)]}
		for r in self.exp_log:
			flat = str(r.get('block_id','')).startswith('calibration:flats-')
			if (r.get('block_id') in done or flat) and r.get('status') == 'good' and r.get('exptime_s'):
				out.add(float(r['exptime_s']))   # the science exposures reported, and every good sky flat
		return sorted({self.standard_time(t) for t in out})

	def standard_time(self,t):
		"""A reported exposure time without the shutter's timing: the telescope's standard exposure time it is within
		dispatch dark_match_frac of, else the time itself (to the ms)."""
		ladder = getattr(self.tel,'standard_exptimes_s',None) or []
		frac = self.cfg['dispatch'].get('dark_match_frac',0.01)
		near = min(ladder,key=lambda x: abs(x - t)) if ladder else None
		return float(near) if near is not None and abs(near - t) <= frac * near else round(float(t),3)

	def flat_filters(self,phase,queue=()):
		"""The filters to flat, in the order first used: at dawn those of tonight's completed observations, at dusk those
		planned (the running block and the queue)."""
		out = []
		if phase == 'dawn':
			for e in self.dsp.log:
				ex = e.get('exposures') or []
				if e.get('status') == 'done' or (ex and e.get('n_good',0) >= len(ex)):
					out += [x[0] for x in ex[:e.get('n_exp',0)]]
		else:
			ids = {r['id']: r for r in self.dsp.requests}
			for b in ([self.current] if self.current else []) + list(queue):
				out += [e['filter'] for e in ids.get(b['id'],{}).get('exposures',[])]
		return list(dict.fromkeys(out))

	def sun_cross(self,mjd,direction):
		"""The Sun crossing the horizon from mjd, to the minute: direction +1 forwards (sunrise after the night's end),
		-1 backwards (sunset before the night's start)."""
		from .flats import sun_altaz
		key = (round(mjd,6),direction)
		cache = getattr(self,'_sun_cross',{})
		if key not in cache:
			m = mjd
			while sun_altaz(self.tel,m)[0] < 0 and abs(m - mjd) < 0.25:
				m += direction / 1440
			cache[key] = m
			self._sun_cross = cache
		return cache[key]

	def sunrise(self):
		return self.sun_cross(self.dsp.mjd1,+1)

	def sunset(self):
		return self.sun_cross(self.dsp.mjd0,-1)

	def flat_sky(self,phase,start,end,model,cf):
		"""
		The twilight sky for the flats as sky(filter, t_s) -> (rate ADU/s, s 1/s) at time t_s (s, MJD x 86400): the
		model (flats.model_fit, from the twilight sky_flats model_twilight names for this phase) at the Sun's altitude then, scaled per filter to the rate measured from tonight's flats in
		this twilight when they report their level (metrics 'level_adu', above bias), else to the median of the other
		filters' scalings.
		"""
		from .flats import model_fit, model_rate, sun_altaz, sky_rate
		key = (phase,round(start,6),round(end,6))
		if getattr(self,'_flat_sun',(None,))[0] != key:
			m = np.arange(start - 5 / 1440,end + 5 / 1440,1 / 1440)
			self._flat_sun = (key,m * DAY,np.array([sun_altaz(self.tel,x)[0] for x in m]))
		_, ts, alt = self._flat_sun
		dadt = np.gradient(alt,ts)
		fits = {}

		def base(f,t):
			if f not in fits:
				fits[f] = model_fit(model,f,(cf.get('model_twilight') or {}).get(phase,phase))
			if fits[f] is None:
				return None, None
			return model_rate(fits[f],float(np.interp(t,ts,alt)),float(np.interp(t,ts,dadt)))

		scale = {}
		for f in {r.get('filter') for r in self.exp_log if str(r.get('block_id','')).startswith(f'calibration:flats-{phase}-')}:
			got = [r for r in self.exp_log if r.get('block_id') == f'calibration:flats-{phase}-{f}' and r.get('status') == 'good'
				   and (r.get('metrics') or {}).get('level_adu') and r.get('exptime_s') and r.get('start_utc')]
			fl = [{'mid_s': Time(r['start_utc']).mjd * DAY + 0.5 * float(r['exptime_s']),'exptime_s': float(r['exptime_s']),
				   'level_adu': float(r['metrics']['level_adu'])} for r in got]
			rate, _ = sky_rate(fl)
			mod = base(f,fl[-1]['mid_s'])[0] if fl else None
			if rate and mod:
				scale[f] = rate / mod
		other = float(np.median(list(scale.values()))) if scale else 1.0

		def sky(f,t):
			r, s = base(f,t)
			return (None, None) if r is None else (r * scale.get(f,other),s)
		return sky, scale

	def flat_plan(self,mjd,dec,queue=()):
		"""
		Tonight's sky flats (telescopes.json sky_flats), at dusk (between sunset and the start of the observing night, in
		the filters planned) and at dawn (between the end of the observing night and sunrise, in the filters of the
		completed observations): up to per_filter flats in each filter. The window (start_utc, end_utc) is the time a
		filter's exposure lies between the shortest exposure, which sets the bright end (the start at dusk, the end at
		dawn), and the filter's cap, which sets the dark end. How many fit and when (flats.capacity, readout and filter
		changes included) follows the twilight sky model (flats.model_fit; the measured sky once flats report their
		level): a filter's flats run while its exposure to the target level lies between the shortest exposure and the
		filter's cap (sky_flats max_exptime_s, where star trails stop vanishing in the median flat); filters are taken
		whole, the one whose time ends first first, and the highest priority (flats.filter_order) keeps its count when
		not all fit. The field is on the antisolar side of the solar vertical, moved off the nominal zenith offset only
		to get out of cloud on tonight's latest cloud map (flats.best_pointing); skipped when every offset is cloudy or
		the weather has the telescope closed. A filter is done when its flats are reported good (block_id
		'calibration:flats-<dusk|dawn>-<filter>'); the window's end ends them. Returns None without sky flats.
		"""
		cf = self.tel.sky_flats
		if not cf or not cf.get('enabled'):
			return None
		from .flats import best_pointing, capacity, filter_order, pointing
		d, n = self.dsp, int(cf.get('per_filter',10))
		phase = 'dusk' if mjd < d.mjd0 else 'dawn'
		start, end = (self.sunset(),d.mjd0) if phase == 'dusk' else (d.mjd1,self.sunrise())
		records = json.load(open(cf['records'])) if cf.get('records') and os.path.exists(cf['records']) else None
		model = json.load(open(os.path.join(os.path.dirname(__file__),'data',cf['model'])))['model'] if cf.get('model') else {}
		order = filter_order(self.flat_filters(phase,queue),records)
		sets = []
		for f in order:
			bid = f'calibration:flats-{phase}-{f}'
			got = [r for r in self.exp_log if r.get('block_id') == bid and r.get('status') == 'good']
			sets.append({'id': bid,'name': f'Sky flats {f}','filter': f,'count': n,'done': len(got),'status': 'done' if len(got) >= n else 'pending'})
		target = cf.get('target_fraction',0.5) * (cf.get('saturation_adu',65535) - cf.get('bias_adu',0))
		caps = cf.get('max_exptime_s') or {}
		caps = {f: float(caps.get(f,self.tel.max_exptime_s)) if isinstance(caps,dict) else float(caps) for f in order}
		sky, scale = self.flat_sky(phase,start,end,model,cf)
		run = lambda t0, want: capacity([x['filter'] for x in sets],want,t0,end * DAY,lambda f, t: sky(f,t) if sky(f,t)[0] is not None else (0.0,None),
										target,self.tel.min_exptime_s,caps,self.tel.standard_exptimes_s,self.tel.readout_s,self.tel.filter_time)
		# the flats' window: from sunset to sunrise, the time any filter's exposure lies between the shortest exposure (the
		# bright end: the start at dusk, the end at dawn) and its cap (the dark end)
		usable = [u for u in run(start * DAY,{})['usable'].values() if u]
		w0, w1 = (min(u[0] for u in usable) / DAY,max(u[1] for u in usable) / DAY) if usable else (start,end)
		cap = run(max(mjd,start) * DAY,{x['filter']: x['count'] - x['done'] for x in sets})
		for x in sets:
			x['fits'] = x['done'] + cap['count'][x['filter']]
			u = cap['usable'][x['filter']]
			x['usable_utc'] = [iso(u[0] / DAY),iso(u[1] / DAY)] if u else None
			x['max_exptime_s'] = caps[x['filter']]
		seq = [{'filter': q['filter'],'id': f"calibration:flats-{phase}-{q['filter']}",'count': q['count'],'start_utc': iso(q['start_s'] / DAY),
				'end_utc': iso(q['end_s'] / DAY),'exptimes_s': q['exptimes_s']} for q in cap['sequence']]
		plan = {'phase': phase,'sets': sets,'sequence': seq,'start_utc': iso(w0),'end_utc': iso(w1),'sun_down_utc': [iso(start),iso(end)],'target_adu': round(target),
				'first_flat_utc': seq[0]['start_utc'] if seq else None,'sky_scale': {f: round(v,3) for f, v in scale.items()},
				'zenith_offset_deg': cf.get('zenith_offset_deg'),'min_exptime_s': self.tel.min_exptime_s,'max_exptime_s': caps}
		todo = [x for x in sets if x['status'] != 'done']
		self.flats = self.flats or {}
		kept = self.flats.get(phase)
		lead = self.cfg['dispatch'].get('step_s',30) / DAY
		if kept:
			status = kept['status']
		elif not sets:
			status = 'none'
		elif not todo or mjd >= w1 or not usable or (mjd >= w0 and not seq):
			status = 'done'
		elif Time(seq[0]['start_utc']).mjd > mjd + lead:   # the first flat more than a step away
			status = 'waiting'
		else:
			status = 'running'
		if status in ('waiting','running') and seq:
			# the field: the cloud-free zenith offset nearest the nominal on the latest map, chosen now; each set is
			# pointed at that offset's RA and Dec at its planned start (the field drifts with the Sun)
			pt, op, t_map, tried, cloudy = best_pointing(self.tel,mjd,self.viewer,d.clear,cf.get('zenith_offset_deg',20.0),
														 cf.get('zenith_offset_range_deg',[cf.get('zenith_offset_deg',20.0)] * 2),
														 cf.get('zenith_offset_step_deg',10.0),
														 # dusk: maps from 30 min before sunset on (the sky camera's twilight cloud maps start at Sun +2 deg)
														 start - 30 / 1440 if phase == 'dusk' else d.mjd0)
			for q in seq:
				p = pointing(self.tel,Time(q['start_utc']).mjd,pt['zenith_offset_deg'])
				q['pointing'] = {**{k: round(v,4) for k, v in p.items()},'zenith_offset_deg': pt['zenith_offset_deg'],'at_utc': q['start_utc']}
			plan.update(pointing=pt,cloud_opacity=op,cloud_offsets=tried,
						cloud_map_utc=datetime.fromtimestamp(t_map,timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ') if t_map is not None else None)
		if status == 'running':
			why = 'cloud over every flat field on the last cloud map' if cloudy else \
				  'telescope closed for the weather' if dec['action'] == 'close' else None
			if why:
				self.flats[phase], status = {'status': 'skipped','why': why}, 'skipped'
			else:
				plan['active'] = seq[0]['id']
				plan['exptime_s'] = seq[0]['exptimes_s'][0]
		if status == 'done' and not kept and sets and mjd >= w0:
			self.flats[phase] = {'status': 'done','why': 'all reported' if not todo else 'window over' if mjd >= w1 else 'no time left for another flat'}
		plan.update(status=status,why=(self.flats.get(phase) or {}).get('why'))
		return plan

	def calibration(self):
		"""
		The darks tonight's completed observations need: one set of darks_per_exptime per exposure time (dark_times),
		reported by the telescope under block_id 'calibration:darks-<t>s'. A set is done when that many are reported
		good, or, with none reported, when the time spent calibrating on it covers it. Returns
		{'status': 'none'|'pending'|'running'|'done', 'sets': [{'id', 'exptime', 'count', 'done', 'duration_s', 'status'}]}.
		"""
		n = int(self.cfg['dispatch'].get('darks_per_exptime',10))
		spent = (self.calib or {}).get('spent_s',{})
		sets = []
		for t in self.dark_times():
			bid = f'calibration:darks-{t:g}s'
			got = sum(1 for r in self.exp_log if r.get('block_id') == bid and r.get('status') == 'good')
			dur = n * (t + self.tel.readout_s)
			done = got >= n or (got == 0 and spent.get(bid,0) >= dur)
			sets.append({'id': bid,'name': f'Darks {t:g} s','exptime': t,'count': n,'done': got,'duration_s': dur,'status': 'done' if done else 'pending'})
		todo = [x for x in sets if x['status'] != 'done']
		status = 'none' if not sets else 'done' if not todo else 'running' if self.calib and self.calib.get('active') else 'pending'
		return {'status': status,'sets': sets}


	def telemetry(self,now_s):
		"""The telescope's status file (status/<tel>[/<source>]/<date>_<tel>_status.json in the site folder) when under 2 min old."""
		p = os.path.join(self.viewer,'status',self.tel.name,*([self.source] if self.source else []),f'{self.date}_{self.tel.name}_status.json')
		try:
			st = json.load(open(p))
			utc_seconds(st['utc'])
			self.held['telemetry'] = (p,st)
		except (OSError,ValueError,KeyError):   # missing or mid-write: the last good read of this file
			h = self.held.get('telemetry')
			st = h[1] if h and h[0] == p else None
		return st if st and now_s - utc_seconds(st['utc']) <= 120 else None

	def dome_update(self,now_s,mjd):
		"""The dome's state now: the telescope's reported shutter when its status is live, else the moves advised (a move
		done after telescopes.json dome.move_s, or after one scheduler step while that is unset)."""
		st = self.telemetry(now_s)
		m = self.dome.get('moving')
		if st and st.get('shutter') in ('open','closed'):
			self.dome['state'], self.dome['telemetry'] = st['shutter'], True
			if m and st['shutter'] == m['to']:
				self.dome['moving'] = None
			return
		self.dome['telemetry'] = False
		if m:
			move_s = (self.tel.dome or {}).get('move_s')
			if (mjd - m['start_mjd']) * DAY >= move_s if move_s is not None else mjd > m['start_mjd']:
				self.dome.update(state=m['to'],moving=None)

	def dome_open(self):
		return self.dome['state'] == 'open' and not self.dome.get('moving')

	def dome_step(self,mjd,cond,dec,queue,flats):
		"""
		The dome's open and close sequences, which take the place of the current target while they run: open for dusk
		flats (or at the start of the observing night without them), closed and opened again as the weather closes and
		clears, kept open while science or dawn flats remain, and closed once they are done and before the darks.
		"""
		a = dec['action']
		pending = bool(self.current) or bool(queue) or bool(flats and flats['status'] in ('waiting','running'))
		start = self.sunset() if flats is not None else self.dsp.mjd0
		end = self.sunrise() if flats is not None else self.dsp.mjd1
		ncfg = (self.cfg['dispatch'].get('nowcast') or {})
		lull_hold = (self.dome['state'] == 'closed' and not self.dome.get('moving') and self.weather_warnings and ncfg.get('enabled',True)
					 and hasattr(cond,'wind_lull_unsafe_reason')
					 and cond.wind_lull_unsafe_reason(self.tel.name,min_reopen_p15=float(ncfg.get('wind_reopen_min_p15',0.35))))
		if not cond.open or a in ('close','calibrate') or dec.get('hold_closed') or lull_hold:
			want = 'closed'
			if lull_hold and a == 'idle' and not dec.get('hold_closed'):
				dec = {'action': 'idle','reason': lull_hold}
		elif a in ('start','continue','interrupt','flats') or dec.get('hold'):
			want = 'open'
		else:   # idle or abort: open through the observing window while there is work ahead
			want = 'open' if start <= mjd < end and pending else 'closed'
		m = self.dome.get('moving')
		if (m and m['to'] != want) or (not m and self.dome['state'] != want):
			has_quake = any(str(r).startswith('earthquake') for r in (cond.reasons or ()))
			why = ('earthquake' if has_quake else 'weather' if not cond.open else 'darks next' if a == 'calibrate' else 'nothing more tonight') if want == 'closed' else \
				  (f"for {dec['hold']}" if dec.get('hold') else 'for the flats' if a == 'flats' else 'observing')
			self.dome['moving'] = {'to': want,'start_mjd': mjd,'why': why}
			m = self.dome['moving']
		if m:
			return {'action': 'open_dome' if m['to'] == 'open' else 'close_dome','reason': f"{'open' if m['to'] == 'open' else 'close'} the dome: {m['why']}",
					'then': a,'then_reason': dec.get('reason') or dec.get('reasons')}
		return dec

	def dome_plan(self,mjd,cond,queue,flats,calib):
		"""
		The dome moves ahead, for the queue: an opening while the dome is (or is going) closed and science or flats are to
		come (at the start of the night, or when observing begins again after the weather), and a closing while it is open
		and darks are waiting. [{'to', 'why', 'at_utc'}] in order.
		"""
		after = self.dome['moving']['to'] if self.dome.get('moving') else self.dome['state']
		fl = flats if flats and flats['status'] in ('waiting','running') else None
		out = []
		if after == 'closed' and (queue or fl or self.current):
			first = queue[0]['start_mjd'] if queue else None
			at = min(x for x in (first,fl and Time(fl['start_utc']).mjd) if x is not None) if (first or fl) else mjd
			why = 'for the dusk flats' if fl and fl['phase'] == 'dusk' and (not first or Time(fl['start_utc']).mjd <= first) else \
				  'observing begins again' + (' once the weather clears' if not cond.open else '') if self.dsp.log or mjd > self.dsp.mjd0 else 'observing begins'
			out.append({'to': 'open','why': why,'at_utc': iso(max(at,mjd))})
		if (after == 'open' or out) and calib and any(x['status'] != 'done' for x in calib['sets']):
			ends = [q['end_mjd'] for q in queue] + ([Time(fl['end_utc']).mjd] if fl else [])
			out.append({'to': 'closed','why': 'before the darks','at_utc': iso(max(ends + [mjd]))})
		return out

	def tracks(self,mjd,ids,step_min=20.0):
		"""
		The ephemeris tracks of the moving targets among ids (the block under way and the queue), from now to the end of
		the night at about step_min, so the page shows where each is at any moment: {id: {'mjd', 'ra', 'dec'}}.
		"""
		d = self.dsp
		by = {r['id']: r for r in d.requests}
		out = {}
		for k in dict.fromkeys(ids):
			tr = (by.get(k) or {}).get('track')
			if not tr or len(tr.get('mjd',[])) < 2:
				continue
			m = np.asarray(tr['mjd'],float)
			lo, hi = max(int(np.searchsorted(m,mjd)) - 1,0), min(int(np.searchsorted(m,d.mjd1)) + 1,len(m) - 1)
			stride = max(1,int(round(step_min / max(np.median(np.diff(m)) * 1440,1e-6))))
			idx = sorted(set(list(range(lo,hi + 1,stride)) + [hi]))
			out[k] = {'mjd': [round(float(m[i]),6) for i in idx],'ra': [round(float(tr['ra'][i]),6) for i in idx],
					  'dec': [round(float(tr['dec'][i]),6) for i in idx]}
		return out

	def flat_plan_view(self,mjd,queue=()):
		"""Tonight's sky flat plan for the page while science is still under way (no decisions taken from it)."""
		keep = json.loads(json.dumps(self.flats))
		try:
			return self.flat_plan(mjd,{'action': 'view'},queue)
		finally:
			self.flats = keep   # viewing never skips or finishes them

	def ingest(self,mjd,cond=None):
		"""New exposure results: tonight's log, the observing record, and the running block's results."""
		for r in read_new(self.results_path(),self.seen_results):
			if r.get('exptime_s'):   # the exposure as planned, the shutter's timing taken off; the measured time kept
				r['exptime_standard_s'] = self.standard_time(float(r['exptime_s']))
			if self.current is not None and r['block_id'] == self.current['id']:
				hits = [c for c in (self.current.get('satellite_crossings') or []) if int(c.get('exposure',0)) == int(r.get('exposure') or -1)]
				if hits:
					r['possible_satellite_contamination'] = True
					r['satellite_crossings'] = hits
				aur_flag, aur_info = False, None
				if cond is not None and hasattr(cond,'aurora_illumination_at') and self.current.get('i') is not None:
					k_idx = min(max(self.dsp.grid.index(mjd),0),len(self.dsp.grid.mjd) - 1)
					alt_now = float(self.dsp.alt[self.current['i'],k_idx])
					az_now = float(self.dsp.az[self.current['i'],k_idx])
					aur_flag, aur_info = cond.aurora_illumination_at(alt_now,az_now)
				if not aur_flag and self.current.get('possible_aurora_illumination'):
					aur_flag, aur_info = True, self.current.get('aurora_illumination')
				if aur_flag:
					r['possible_aurora_illumination'] = True
					r['aurora_illumination'] = aur_info
					self.current['possible_aurora_illumination'] = True
					if not self.current.get('aurora_illumination'):
						self.current['aurora_illumination'] = aur_info
			self.exp_log = (self.exp_log + [r])[-500:]
			eh = {'kind': 'exposure','mjd': float(mjd),'telescope': self.tel.name,**{k: r.get(k) for k in
				  ('block_id','exposure','status','reason','filter','exptime_s','start_utc','end_utc','file','metrics')}}
			if r.get('possible_satellite_contamination'):
				eh['possible_satellite_contamination'] = True
				eh['satellite_crossings'] = r.get('satellite_crossings',[])
			if r.get('possible_aurora_illumination'):
				eh['possible_aurora_illumination'] = True
				eh['aurora_illumination'] = r.get('aurora_illumination')
			self.dsp.history.add(eh)
			if self.current is not None and r['block_id'] == self.current['id']:
				self.cur_results = [x for x in self.cur_results if x['exposure'] != r['exposure']] + [r]
			elif r['block_id'] in {q['id'] for q in self.dsp.requests}:   # a queued block observed out of sequence
				self.loose[r['block_id']] = [x for x in self.loose.get(r['block_id'],[]) if x['exposure'] != r['exposure']] + [r]
			self.book_unscheduled(r,mjd)

	def book_unscheduled(self,r,mjd):
		"""
		An exposure outside the schedule: an unscheduled programme's (block_id '<programme>:<label>' with the programme
		marked scheduled false, e.g. 'engineering:focus-run' for MJO-E00), an unknown programme's, or a request no longer
		in the pool. Its good time is booked to the programme, and the block is recorded: in the observing record and in
		tonight's log (shown under Completed, or Failed with nothing good), one entry per block that later exposures of the
		same block update.
		"""
		bid = str(r['block_id'])
		prog = bid.split(':',1)[0]
		pc = self.cfg['programmes'].get(prog)
		d = self.dsp
		if pc and pc.get('scheduled',True) and bid in {q['id'] for q in d.requests}:
			return   # a queued block: booked from its reports elsewhere
		good = r['status'] == 'good'
		t = float(r.get('exptime_s') or 0)
		d.used[prog] = d.used.get(prog,0.0) + (t if good else 0.0)
		d.history.add({'kind': 'block','mjd': float(mjd),'start_mjd': float(mjd),'telescope': self.tel.name,'programme': prog,
					   'key': bid,'id': bid,'name': bid.split(':',1)[-1],'status': r['status'],'n_exp': 1,'n_good': int(good),
					   'open_s': t if good else 0.0,'elapsed_s': t,'unscheduled': True})
		start = Time(r['start_utc']).mjd if r.get('start_utc') else mjd
		end = Time(r['end_utc']).mjd if r.get('end_utc') else mjd
		e = next((x for x in reversed(d.log) if x.get('unscheduled') and x['id'] == bid),None)
		if e is None:
			e = {'id': bid,'name': bid.split(':',1)[-1],'programme': prog,'programme_id': r.get('programme_id') or (pc or {}).get('programme_id'),
				 'priority': None,'start_mjd': start,'end_mjd': end,'n_exp': 0,'n_good': 0,'open_s': 0.0,'good_s': 0.0,'results': [],
				 'exposures': [],'unscheduled': True,'reason': 'not scheduled'}
			d.log.append(e)
		e['results'] = [x for x in e['results'] if x['exposure'] != r['exposure']] + [r]
		e['exposures'] = [[x.get('filter'),x.get('exptime_standard_s') or x.get('exptime_s')] for x in e['results']]
		e['n_exp'], e['n_good'] = len(e['results']), sum(x['status'] == 'good' for x in e['results'])
		e['open_s'] = sum(float(x.get('exptime_s') or 0) for x in e['results'])
		e['good_s'] = sum(float(x.get('exptime_s') or 0) for x in e['results'] if x['status'] == 'good')
		e['start_mjd'], e['end_mjd'] = min(e['start_mjd'],start), max(e['end_mjd'],end)
		e['start_utc'], e['end_utc'] = iso(e['start_mjd']), iso(e['end_mjd'])
		e['status'] = 'done' if e['n_good'] else 'failed'
		for k, v in (('target',r.get('name') or r.get('target')),('ra_deg',r.get('ra_deg')),('dec_deg',r.get('dec_deg'))):   # as the telescope reports them
			if v is not None:
				e[k] = v
		if e.get('target'):
			e['name'] = e['target']

	def adopt(self,j,mjd):
		"""Request j as a running block, as the telescope (or its reports) shows it: started at its first report, else now,
		with the request's remaining exposures."""
		d, r = self.dsp, self.dsp.requests[j]
		try:
			k = d.grid.index(mjd)
			alt, az = float(d.alt[j,k]), float(d.az[j,k])
		except (IndexError,ValueError):
			alt, az = d.pointing
		starts = [Time(x['start_utc']).mjd for x in self.loose.get(r['id'],[]) if x.get('start_utc')]
		blk = {'covers': [],'pointing': [None,None],'i': j,'id': r['id'],'name': r['name'],'programme': r['programme'],
			   'priority': int(r['priority']),'start_mjd': min(starts + [mjd]),'overhead_s': 0.0,'duration_s': float(d.dur[j]),
			   'exposures': [list(e) for e in d.exps[j][d.p[j]:]],'cloud_ext_mag': 0.0,'exp_scale': 1.0,'cloud_plan': None,
			   'alt': alt,'az': az,'p_clear': 1.0,'urgency': 0.0,'confirmed': True,'adopted': True}
		d.evaluate_satellites(blk)
		return blk

	def book(self,blk,results,mjd,status,reason=None):
		"""Book a block from the telescope's reports: its exposures, good ones and good open-shutter time, ended at its last
		report (else now), into tonight's record with what the page shows of it."""
		times = {i + 1: e[1] for i, e in enumerate(blk['exposures'])}
		good = [x for x in results if x['status'] == 'good']
		good_s = sum(float(x.get('exptime_s') or times.get(x['exposure'],0)) for x in good)
		ends = [Time(x['end_utc']).mjd for x in results if x.get('end_utc')]
		keep = self.current, self.cur_results, self.cur_samples
		self.current, self.cur_results, self.cur_samples = blk, list(results), []
		self.dsp.record(blk,max(ends) if ends else mjd,len(results),status,n_good=len(good),good_s=good_s)
		self.finish(reason)
		self.current, self.cur_results, self.cur_samples = keep

	def follow_telescope(self,now_s,mjd):
		"""
		The telescope's live status (telemetry) decides the running block: a queued block it reports working on becomes the
		current target whatever the scheduler advised. A block the scheduler started that the telescope never took up is
		dropped unbooked; one it worked on is booked with what it reported, as interrupted.
		"""
		st = self.tel_state = self.telemetry(now_s)
		bid = (st or {}).get('block_id')
		if not bid:
			return
		d, c = self.dsp, self.current
		ids = {r['id']: i for i, r in enumerate(d.requests)}
		if c is not None and c['id'] == bid:
			c['confirmed'] = True
			return
		if bid not in ids:
			return
		if c is not None and (c.get('confirmed') or self.cur_results):
			self.book(c,self.cur_results,mjd,'interrupted',f"the telescope moved to {d.requests[ids[bid]]['name']}")
		self.current = self.adopt(ids[bid],mjd)
		self.cur_results, self.cur_samples = self.loose.pop(bid,[]), []

	def book_loose(self,mjd):
		"""Queued blocks observed out of sequence: booked once every remaining exposure is reported (done) or one is aborted,
		or as incomplete when no report came for result_grace_s; booked, they leave the queue for Completed or Failed."""
		d = self.dsp
		ids = {r['id']: i for i, r in enumerate(d.requests)}
		grace = self.cfg['dispatch'].get('result_grace_s',600) / DAY
		for bid in list(self.loose):
			rs, j = self.loose[bid], ids.get(bid)
			if j is None or not rs:
				del self.loose[bid]
				continue
			blk = self.adopt(j,mjd)
			ends = [Time(x['end_utc']).mjd for x in rs if x.get('end_utc')]
			if any(x['status'] == 'aborted' for x in rs):
				status = 'aborted'
			elif len(rs) >= len(blk['exposures']):
				status = 'done'
			elif ends and mjd > max(ends) + grace and (self.tel_state or {}).get('block_id') != bid:
				status = 'incomplete'
			else:
				continue
			why = next((x.get('reason') or 'aborted by the telescope' for x in rs if x['status'] == 'aborted'),None)
			self.book(blk,rs,mjd,status,why or ('observed out of sequence' if status == 'done' else 'no further reports'))
			del self.loose[bid]

	def results_path(self):
		return obs_path(self.results_root,self.tel.name,self.date,self.source)

	def reported(self):
		"""The running block's reported exposures: (number reported, number good, good open-shutter s, aborted)."""
		c, rs = self.current, self.cur_results
		times = {i + 1: e[1] for i, e in enumerate(c['exposures'])}
		good = [r for r in rs if r['status'] == 'good']
		good_s = sum(float(r.get('exptime_s') or times.get(r['exposure'],0)) for r in good)
		return len(rs), len(good), good_s, any(r['status'] == 'aborted' for r in rs)

	def executor(self,mjd):
		"""
		The running block's progress: from the telescope's exposure results when it reports them (done when every
		exposure is reported, aborted when one says so, incomplete result_grace_s after the planned end), else the
		executor file, else the planned end (advisory mode). Returns 'running', or (status, n_exp, n_good, good_s).
		"""
		c = self.current
		end = c['start_mjd'] + (c['overhead_s'] + c['duration_s']) / DAY
		if self.cur_results:
			n, ng, gs, ab = self.reported()
			if ab:
				return 'aborted', n, ng, gs
			if n >= len(c['exposures']):
				return 'done', n, ng, gs
			on = (self.tel_state or {}).get('block_id') == c['id']
			if mjd > end + self.cfg['dispatch'].get('result_grace_s',600) / DAY and not on:
				return 'incomplete', n, ng, gs
			return 'running'
		p = os.path.join(self.work,f'executor_{self.tag}.json')
		if os.path.exists(p):
			e = json.load(open(p))
			if e.get('id') == c['id'] and e.get('status') in ('done','aborted'):
				return e['status'], int(e.get('n_exp',0)), None, None
			if e.get('id') == c['id']:
				return 'running'
		if self.tel_state is not None:   # live telemetry: the telescope's own state, never the planned end
			if self.tel_state.get('block_id') == c['id'] or mjd <= end + self.cfg['dispatch'].get('result_grace_s',600) / DAY:
				return 'running'
			return ('incomplete' if c.get('confirmed') else 'not started'), 0, 0, 0.0
		return ('done',len(c['exposures']),None,None) if mjd >= end else 'running'

	def describe(self,i,mjd):
		"""
		Everything an observer needs to set up request i starting at mjd: programme and its ID, position (J2000) at mjd
		and the rates of a moving target, magnitude, exposures with their predicted S/N, altitude, airmass, Moon
		distance and the window's end.
		"""
		d = self.dsp
		r = d.requests[i]
		pc = self.cfg['programmes'].get(r['programme'],{})
		ra, dec = (float(x[0]) for x in positions(r,[mjd]))
		rah, decd = sexagesimal(ra,dec)
		out = {'id': r['id'],'name': r['name'],'programme': r['programme'],'programme_id': pc.get('programme_id'),
			   'programme_name': pc.get('name'),'priority': int(r['priority']),'too': bool(r.get('too')),
			   'ra_deg': ra,'dec_deg': dec,'ra_hms': rah,'dec_dms': decd,'equinox': 'J2000','moving': 'track' in r,
			   'magnitude': r.get('magnitude'),'exposures': r['exposures'],'n_exp': int(d.n_exp[i]),
			   'exp_done': int(d.p[i]),'duration_s': float(d.dur[i]),'visits_left': int(d.remaining(r)),
			   'cadence_s': r.get('cadence_s'),'allocation': r.get('allocation'),'source': r.get('source'),'links': links(r),
			   'cloud_table': [[e,d.cloud_plan(i,e)] for e in CLOUD_GRID_MAG]}
		if 'track' in r:   # rates over the next 10 min ("/s: coordinate dRA/dt for equatorial drives / Teljoy TraRA, plus sky dRA/dt*cos(Dec) and dDec/dt)
			ra1, dec1 = (float(x[0]) for x in positions(r,[mjd + 10 / 1440]))
			dra_deg = (ra1 - ra + 180) % 360 - 180
			ddec_deg = dec1 - dec
			cos_dec = float(np.cos(np.radians(0.5 * (dec + dec1))))
			out['rate_ra_arcsec_s'] = dra_deg * 3600 / 600              # coordinate dRA/dt ("/s, no cos Dec: B&C Teljoy TraRA)
			out['rate_ra_cosdec_arcsec_s'] = out['rate_ra_arcsec_s'] * cos_dec   # plane-of-sky dRA/dt * cos Dec ("/s)
			out['rate_dec_arcsec_s'] = ddec_deg * 3600 / 600            # dDec/dt ("/s: Teljoy TraDEC; coordinate == sky)
			out['rate_arcsec_s'] = float(np.hypot(out['rate_ra_cosdec_arcsec_s'],out['rate_dec_arcsec_s']))
			out['rate_ra_arcsec_min'] = out['rate_ra_cosdec_arcsec_s'] * 60
			out['rate_dec_arcsec_min'] = out['rate_dec_arcsec_s'] * 60
		sky_rate_min = (out['rate_arcsec_s'] * 60) if 'rate_arcsec_s' in out else r.get('rate')
		meta = r.get('meta') or {}
		if sky_rate_min or ('track' in r):   # how to track it: non-sidereally on telescopes with nonsidereal_tracking (except explicit sidereal_ambush passes), else sidereally
			ambush = meta.get('tracking_strategy') == 'sidereal_ambush'
			nonsid = bool(self.tel.nonsidereal_tracking and not ambush)
			longest = max((float(e['exptime']) for e in r['exposures']),default=0.0)
			r_min = float(sky_rate_min or 0.0)
			r_s = r_min / 60.0
			if 'rate_arcsec_s' not in out:
				out['rate_arcsec_s'] = r_s
			out['tracking'] = {'mode': 'non-sidereal' if nonsid else 'sidereal',
							   'rate_arcsec_s': r_s,
							   'rate_ra_arcsec_s': out.get('rate_ra_arcsec_s'),
							   'rate_ra_cosdec_arcsec_s': out.get('rate_ra_cosdec_arcsec_s'),
							   'rate_dec_arcsec_s': out.get('rate_dec_arcsec_s'),
							   'ra_rate_convention': 'dRA/dt coordinate rate (no cos Dec; sky rate / cos Dec, as Teljoy TraRA)',
							   'rate_arcsec_min': r_min,
							   'max_trail_arcsec': self.tel.max_trail(),'trail_limit_s': None if (nonsid or r_min <= 0) else float(self.tel.max_exptime(r_min)),
							   'longest_exposure_s': longest,'trail_arcsec': None if nonsid else r_s * longest}
		if meta.get('norad_id'):
			out['satellite_target'] = {
				'norad_id': int(meta['norad_id']),
				'strategy': meta.get('tracking_strategy','sidereal_ambush'),
				'crossing_utc': meta.get('crossing_utc'),
				'rate_arcsec_s': meta.get('rate_arcsec_s'),
				'range_km': meta.get('range_km'),
				'max_alt_deg': meta.get('max_alt_deg')
			}
		j = min(max(d.grid.index(mjd),0),len(d.grid.mjd) - 1)
		alt, az = float(d.alt[i,j]), float(d.az[i,j])
		out.update(alt_deg=alt,az_deg=az,airmass=float(d.airmass[i,j]) if alt > 0 else None,
				   moon_sep_deg=float(separation(alt,az,d.grid.moon_alt[j],d.grid.moon_az[j])))
		if r.get('windows'):
			out['window_end_utc'] = iso(max(b for _, b in r['windows']))
			out['last_night'] = bool(d.later_nights()[i] == 0)
		return out

	def target_index(self,mjd):
		"""Every target in the night's pool for this telescope, for name look-up on the site: name, id, programme ID, and
		J2000 position now (moving targets along their track)."""
		d = self.dsp
		out = []
		for r in d.requests:
			ra, dec = (float(x[0]) for x in positions(r,[mjd]))
			out.append({'name': r['name'],'id': r['id'],'programme_id': self.cfg['programmes'].get(r['programme'],{}).get('programme_id'),
						'ra_deg': round(ra,5),'dec_deg': round(dec,5),'moving': 'track' in r})
		return out

	def sky(self,mjd,cond=None):
		"""Sun and Moon now and the telescope's limits (plus any active southern aurora avoidance zone), for the observer's sky view."""
		d, t = self.dsp, self.tel
		j = min(max(d.grid.index(mjd),0),len(d.grid.mjd) - 1)
		g = d.grid
		az_zone = cond.aurora_avoid_zone() if (cond is not None and hasattr(cond,'aurora_avoid_zone')) else None
		return {'sun_alt_deg': float(g.sun_alt[j]),'moon_alt_deg': float(g.moon_alt[j]),'moon_az_deg': float(g.moon_az[j]),
				'moon_illum': float(g.moon_illum[j]),'night_start_utc': iso(g.mjd[0]),'night_end_utc': iso(d.mjd1),
				'limits': {'min_alt_deg': t.min_alt_deg,'science_min_alt_deg': t.science_min_alt_deg,'max_airmass': t.max_airmass,
						   'min_moon_deg': t.min_moon_deg,'moon_slit': t.moon_slit,'sun_max_alt_deg': t.sun_max_alt_deg,
						   'closure': t.closure,'clear_opacity': d.clear,'windshield': t.windshield,
						   'aurora_avoid_zone': az_zone}}

	def others_done(self):
		"""
		Visits the other telescopes completed since the last step (the shared observing record): a request also in
		this pool (a cloud handover's standby copy, or the request it stands in for) counts as done here, so it is not
		observed twice.
		"""
		d = self.dsp
		ids = {r['id'] for r in d.requests}
		for rec in d.history.refresh(skip_telescope=self.tel.name):
			if rec.get('kind') == 'visit' and rec.get('id') in ids:
				d.done[rec['id']] = d.done.get(rec['id'],0) + 1
				d.last[rec['id']] = rec['mjd']
				d.last_key[rec['key']] = rec['mjd']

	def step(self,now_s=None):
		now_s = now_s or time.time()
		mjd = Time(now_s,format='unix').mjd
		self.load()
		d = self.dsp
		d.sat_catalog = load_viewer_catalog(self.viewer)
		self.update_last(now_s)
		cond = live_conditions(self.viewer,self.tel.closure,now_s,**{k: self.cfg['dispatch'][k] for k in ('weather_max_age_s','sky_max_age_s')},
							   clear=d.clear,last=self.last,standdown=standdowns(self.cfg),held=self.held,
							   aurora_max_age_s=self.cfg['dispatch'].get('aurora_max_age_s',900),
							   quake_max_age_s=self.cfg['dispatch'].get('quake_max_age_s',300),
							   quake_latch=self.quake_latch,
							   nowcast_max_age_s=self.cfg['dispatch'].get('nowcast_max_age_s',360))
		if not self.weather_warnings:   # simulated stream with weather warnings off: weather never closes it; seismic safety, cloud and aurora still count
			q_reasons = [r for r in cond.reasons if str(r).startswith('earthquake')]
			cond = Conditions(not q_reasons,q_reasons,cond.sky,cond.weather,cond.utc_s,aurora=cond.aurora,quake=cond.quake,nowcast=None)
		self.ingest(mjd,cond)
		self.others_done()
		self.follow_telescope(now_s,mjd)
		self.book_loose(mjd)
		if self.current is not None:
			self.sample(mjd,cond)
			st = self.executor(mjd)
			if st != 'running':
				d.record(self.current,mjd,st[1],st[0],n_good=st[2],good_s=st[3])
				why = next((r.get('reason') or 'aborted by the telescope' for r in self.cur_results if r['status'] == 'aborted'),None) if st[0] == 'aborted' else \
					  'not taken up by the telescope' if st[0] == 'not started' else None
				self.finish(why)
				self.current, self.cur_results = None, []
		dec = d.decide(mjd,cond,self.current)
		# while the telescope reports working on the running block, the decision is advice: the block ends on its reports
		on = self.current is not None and (self.tel_state or {}).get('block_id') == self.current['id']
		if dec['action'] in ('close','abort','interrupt') and self.current is not None and not on:
			if self.cur_results:   # what the telescope reported, else the exposures the planned times allow
				n, ng, gs, _ = self.reported()
				d.record(self.current,mjd,n,'aborted',n_good=ng,good_s=gs)
			else:
				d.record(self.current,mjd,self.exposures_done(mjd),'aborted')
			why = dec.get('reason') or dec.get('reasons')
			self.finish('; '.join(why) if isinstance(why,list) else why)
			self.current, self.cur_results = None, []
		self.dome_update(now_s,mjd)
		if dec['action'] in ('start','interrupt') and not self.dome_open():
			ncfg = (self.cfg['dispatch'].get('nowcast') or {})
			lull_why = cond.wind_lull_unsafe_reason(self.tel.name,min_reopen_p15=float(ncfg.get('wind_reopen_min_p15',0.35))) if (self.weather_warnings and ncfg.get('enabled',True) and hasattr(cond,'wind_lull_unsafe_reason')) else None
			if lull_why:
				dec = {'action': 'idle','reason': lull_why,'hold_closed': True}
			else:
				dec = {'action': 'idle','reason': f"the dome opens first for {dec['name']}",'hold': dec['name']}   # started once it is open
		if dec['action'] in ('start','interrupt') and not on:
			self.current = {k: v for k, v in dec.items() if k not in ('action','reason')}
			self.cur_results, self.cur_samples = [], []
			self.sample(mjd,cond)
		queue = d.project(mjd,self.current)
		# the science queue cleared (no block running, none planned): a queue of darks for the completed observations,
		# whatever the weather (dome closed); science that turns up later goes first, and the darks resume after it
		self.calib = self.calib or {'spent_s': {}}
		# sky flats: at dusk before the night (whatever is queued), at dawn once the science queue has cleared, then the darks
		dusk = mjd < d.mjd0
		trigger = self.current is None and dec['action'] in ('idle','close') and not dec.get('hold') and (dusk or not queue)
		flats = self.flat_plan(mjd,dec,queue) if trigger else self.flat_plan_view(mjd,queue)
		if flats and flats['status'] in ('waiting','running') and trigger:
			if flats['status'] == 'running':
				act = next(x for x in flats['sets'] if x['id'] == flats['active'])
				dec = {'action': 'flats','reason': f"{flats['phase']} sky flats: {act['name']}, {flats['exptime_s']:g} s"}
			elif dec['action'] == 'close':   # flats still to come do not stand in for a closure (limits, or no live weather)
				pass
			elif dusk:
				dec = {'action': 'idle','reason': f"dusk sky flats from {(flats['first_flat_utc'] or flats['start_utc'])[11:16]} UTC"}
			else:
				dec = {'action': 'idle','reason': f"science queue cleared; dawn sky flats from {(flats['first_flat_utc'] or flats['start_utc'])[11:16]} UTC, then darks"}
		calib = self.calibration()
		todo = [x for x in calib['sets'] if x['status'] != 'done']
		if self.current is None and not queue and not dusk and todo and dec['action'] in ('idle','close') and not (flats and flats['status'] in ('waiting','running')):
			act = todo[0]
			last = self.calib.get('last_mjd')
			if self.calib.get('active') == act['id'] and last is not None and (mjd - last) * DAY < 3 * self.cfg['dispatch'].get('step_s',30):
				self.calib['spent_s'][act['id']] = self.calib['spent_s'].get(act['id'],0) + (mjd - last) * DAY
			self.calib.update(active=act['id'],last_mjd=mjd)
			calib = self.calibration()
			todo = [x for x in calib['sets'] if x['status'] != 'done']
			if todo:
				dec = {'action': 'calibrate','reason': f"darks for tonight's completed observations: {todo[0]['name']}"}
				calib['active'] = todo[0]['id']
		else:
			self.calib.update(active=None,last_mjd=None)
		if dec['action'] == 'idle' and calib['status'] == 'done' and not queue and self.current is None:
			dec = {'action': 'idle','reason': 'science queue cleared; darks done'}
		dec = self.dome_step(mjd,cond,dec,queue,flats)
		dome_plan = self.dome_plan(mjd,cond,queue,flats,calib)
		ids = {r['id']: i for i, r in enumerate(d.requests)}
		block = None
		if self.current is not None:
			c = self.current
			block = dict(c,results=self.cur_results,start_utc=iso(c['start_mjd']),end_utc=iso(c['start_mjd'] + (c['overhead_s'] + c['duration_s']) / DAY),
						 setup=self.describe(c['i'],max(mjd,c['start_mjd'])),covers_names=[d.requests[ids[x]]['name'] for x in c.get('covers',[]) if x in ids],
						 pointing_hms=sexagesimal(*c['pointing']) if c.get('pointing') and c['pointing'][0] is not None else None)
		order = ([self.current['id']] if self.current is not None else []) + [q['id'] for q in queue if q['id'] in ids]
		self.flag_jumps(order,mjd)
		if block is not None:
			block['jumped_utc'] = self.jumped.get(block['id'])
		queue_out = []
		for q_idx, q in enumerate(queue):
			if q['id'] not in ids:
				continue
			q_item = dict(q,start_utc=iso(q['start_mjd']),end_utc=iso(q['end_mjd']),setup=self.describe(ids[q['id']],q['start_mjd']),
						  jumped_utc=self.jumped.get(q['id']))
			if q_idx == 0:
				q_aur_flag, q_aur_info = cond.aurora_illumination_at(q_item['setup'].get('alt_deg'),q_item['setup'].get('az_deg')) if hasattr(cond,'aurora_illumination_at') else (False,None)
				q_item.update(possible_aurora_illumination=bool(q_aur_flag),aurora_illumination=q_aur_info)
				if d.sat_catalog is not None:
					q_blk = {'i': ids[q['id']],'start_mjd': q['start_mjd'],'overhead_s': 0.0,
							 'exposures': [list(e) for e in d.exps[ids[q['id']]][d.p[ids[q['id']]]:]],'pointing': [None,None]}
					d.evaluate_satellites(q_blk)
					q_item.update(possible_satellite_contamination=q_blk['possible_satellite_contamination'],
								  satellite_crossings=q_blk['satellite_crossings'],
								  satellite_avoided=q_blk['satellite_avoided'],
								  satellite_hold_s=q_blk['satellite_hold_s'])
			queue_out.append(q_item)
		out = {'utc': iso(mjd),'valid_until_utc': iso(mjd + self.cfg['dispatch'].get('advice_max_age_s',60) / DAY),'telescope': self.tel.name,'telescope_name': self.tel.config.get('name'),'action': dec['action'],
			   'reason': dec.get('reason') or dec.get('reasons'),'then': dec.get('then'),'then_reason': dec.get('then_reason'),'block': block,
			   'conditions': cond.summary(),'sky': self.sky(mjd,cond),
			   'queue': queue_out,
			   'tonight': d.log,'used_s': d.used,'exposure_results': self.exp_log[-200:],'results_file': self.results_path(),'night': self.date,'pool_built_utc': iso(self.pool_mjd),
			   'targets': self.target_index(mjd),'calibration': calib,'flats': flats,'dome': self.dome,'dome_plan': dome_plan,'stream': self.source or 'real','weather_warnings': self.weather_warnings,
			   'telescope': {k: self.tel_state.get(k) for k in ('utc','status','block_id','current_target','exposing','shutter','filter','alt_deg','az_deg')} if self.tel_state else None,
			   'programmes': {k: {'programme_id': v.get('programme_id'),'name': v.get('name')} for k, v in self.cfg['programmes'].items()
							  if self.tel.name in v.get('telescopes',[])}}
		folder = os.path.join(self.out,self.tel.name,*(['sim'] if self.source == 'sim' else []))
		os.makedirs(folder,exist_ok=True)
		log = os.path.join(self.work,f'{self.date}_{self.tag}_decisions.jsonl')
		with open(log,'a') as f:
			f.write(json.dumps({k: out[k] for k in ('utc','action','reason')} | {'block': self.current and self.current['id']}) + '\n')
		out['closures'] = closures(log)   # tonight's weather closures, for the page's night timeline
		out['tracks'] = self.tracks(mjd,([self.current['id']] if self.current else []) + [q['id'] for q in queue])
		update_json(os.path.join(folder,f'{self.date}_{self.tel.name}_schedule.json'),out)
		self.save()
		return out

	def flag_jumps(self,order,mjd):
		"""
		Alerts and targets of opportunity (too requests, or programmes in the dispatch config's alert_programmes) that
		jumped the queue: new ahead of a target already planned, or moved ahead of their place in the previous step's
		plan. A flag stays until the request leaves the plan (observed or dropped). The first step only records the order.
		"""
		d = self.dsp
		alerts = set(self.cfg['dispatch'].get('alert_programmes',['neo','fink','inbox']))
		byid = {r['id']: r for r in d.requests}
		if self.prev_order is not None:
			prev = {k: i for i, k in enumerate(self.prev_order)}
			for i, k in enumerate(order):
				r = byid.get(k)
				if r is None or k in self.jumped or not (r.get('too') or r['programme'] in alerts):
					continue
				ahead = order[i + 1:]
				new_ahead = k not in prev and any(x in prev for x in ahead)
				moved = k in prev and any(x in prev and prev[x] < prev[k] for x in ahead)
				if new_ahead or moved:
					self.jumped[k] = iso(mjd)
		self.jumped = {k: v for k, v in self.jumped.items() if k in order}
		self.prev_order = order

	def exposures_done(self,mjd):
		c = self.current
		t = c['start_mjd'] + c['overhead_s'] / DAY
		n = 0
		for _, exp in c['exposures']:
			t += (exp + self.tel.readout_s) / DAY
			if t > mjd:
				break
			n += 1
		return n


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--telescope',default='moa')
	ap.add_argument('--pool',required=True)
	ap.add_argument('--viewer',required=True)
	ap.add_argument('--out',required=True)
	ap.add_argument('--history',help='observing record (JSON lines); default <out>/history.jsonl')
	ap.add_argument('--results',help='root of the exposure results (otehiwai_po.results): <results>/<telescope>/<date>_<telescope>_obs.json; default <work>/observation')
	ap.add_argument('--work',help='folder for the runner state, decision log and executor file; default the pool folder')
	ap.add_argument('--every',type=float,default=0,help='seconds between decisions; 0 runs once')
	ap.add_argument('--poll',type=float,default=5,help='seconds between checks of the exposure reports and the weather between '
					'decisions: a new report or weather record brings the next decision forward')
	ap.add_argument('--phase',type=float,help='run each poll and decision at this many seconds past a multiple of --poll on the wall '
					'clock (mjo_feeds feed_slots.sh), so the runner keeps its own slot apart from the feeds that write and read the '
					'same files; unset: --poll after the last check')
	ap.add_argument('--source',choices=['real','sim'],help="the stream: 'real' (the telescope) or 'sim' (its simulation), read from "
					"status/<telescope>/<source>/ and <results>/<telescope>/<source>/; 'sim' writes <out>/<telescope>/sim/ and keeps its own "
					"state, decision log and observing record (<history>_sim). Unset: the folders without the stream level")
	a = ap.parse_args()
	r = Runner(a.telescope,a.pool,a.viewer,a.out,a.history,a.results,a.work,a.source)
	def stamps(prev=None):   # exposure reports, earthquake state/latch, weather and aurora: a change decides at once
		out = []
		for k, f in enumerate((r.results_path(),os.path.join(r.viewer,'quake_state.json'),os.path.join(r.viewer,'quake_latch.json'),os.path.join(r.viewer,'weather_state.json'),os.path.join(r.viewer,'aurora_state.json'),os.path.join(r.viewer,'nowcast_state.json'))):
			try:
				out.append(os.stat(f).st_mtime_ns)
			except OSError:   # momentarily missing (the feed replacing it): not a change
				out.append(prev[k] if prev else None)
		return out

	def wait():   # until the next check: this runner's slot (--phase), else --poll from now
		if a.phase is None:
			time.sleep(max(0,min(a.poll,a.every - (time.time() - t))))
		else:
			time.sleep(a.poll - ((time.time() - a.phase) % a.poll))

	if a.every and a.phase is not None:
		time.sleep(a.poll - ((time.time() - a.phase) % a.poll))
	while True:
		t = time.time()
		o = r.step()
		print(o['utc'],o['action'],o['block'] and o['block']['name'],len(o['queue']),'queued',flush=True)
		if not a.every:
			break
		# until the next decision, check the exposure reports and the weather every --poll seconds; a new report or a new
		# weather record decides at once
		seen = stamps()
		while time.time() - t < a.every - (a.poll / 2 if a.phase is not None else 0):
			wait()
			now = stamps(seen)
			if now != seen:
				break


if __name__ == '__main__':
	main()
