"""
Dynamic dispatch scheduler: at each decision it takes the live conditions and picks the best request that can start
now and finish before its target sets, instead of following a plan made in the afternoon.

Visibility (altitude, airmass, Sun, Moon distance and the Moon in the dome slit, windows) is computed once per night for every request on a time grid, as
a cumulative count, so a decision is a few array operations however many requests there are. Choice: the lowest
priority number among the feasible requests (as the original PriorityScheduler), then the highest merit,
	merit = p_clear * efficiency * (1 + urgency) / airmass * share,
p_clear the forecast fraction of the block the target stays clear (1 without a forecast), efficiency the open-shutter
fraction of the block with the slew and filter change, urgency the block length over the time the target can still
be observed tonight, and share the programme's time share over its use tonight (1 when shares are not set).
Priority 0 requests (targets of opportunity) interrupt a running block of any other priority. Requests on the last
night of their observing window are chosen next when they are in clear sky, ahead of the merit ranking.
"""
import json
import os
import numpy as np
from .observatory import Telescope, NightGrid, separation, precess, night_bounds, load_config, in_slit
from .request import duration, exposure_list, exposure_times, open_time, positions, check
from .conditions import assumed_clear
from .history import History, target_key

DAY = 86400.0


class Dispatcher():
	def __init__(self,telescope,requests,mjd0,mjd1,programmes=None,step_s=None,history=None,sat_catalog=None):
		"""
		Dispatcher for one telescope and night (mjd0 to mjd1) over a list of requests. history (History) holds the
		successful visits of earlier nights; visits completed tonight are appended to it. sat_catalog (SatelliteCatalog)
		enables live satellite streak avoidance and contamination flagging.
		"""
		self.tel = telescope if isinstance(telescope,Telescope) else Telescope(telescope)
		self.cfg = programmes or load_config('programmes.json')
		self.sat_catalog = sat_catalog
		d = self.cfg.get('dispatch',{})
		self.step_s = step_s or d.get('step_s',60)
		# cloud: a line of sight is usable up to max_extinction_mag of cloud extinction (opacity = 1 - transmission);
		# exposures are lengthened to keep their S/N (extinction_scale)
		self.max_ext = d.get('max_extinction_mag')
		self.abort_ext = d.get('abort_extinction_mag',3.0)
		self.clear = 1 - 10 ** (-0.4 * self.max_ext) if self.max_ext is not None else self.cfg.get('clear_opacity',0.3)
		self.grid = NightGrid(self.tel,mjd0,mjd1,self.step_s)
		self.mjd0, self.mjd1 = mjd0, mjd1
		self.done = {}
		self.progress = {}
		self.last = {}
		self.used = {}
		self.log = []
		self.pointing = (np.nan,np.nan)
		self.filter = None
		self.requests = []
		self.known_mjd = None
		self.history = history if history is not None else History()
		win = d.get('history_window_days',30.0)
		self.hist_last = self.history.last_success(before=mjd0)
		self.hist_used = self.history.open_s(mjd0 - win,mjd0)
		self.limit_left = self.time_limits(mjd0)
		self.last_key = {}
		self._projecting = False
		self.set_requests(requests)

	def time_limits(self,mjd0):
		"""
		Allocation left at the start of the night (seconds) per programme with a total time limit: time_limit_h less
		the successful observing time (good open-shutter seconds, all telescopes) charged since time_limit_start (mjd
		or ISO UTC; the start of the record when not set).
		"""
		from .request import as_mjd
		out = {}
		for p, pc in self.cfg.get('programmes',{}).items():
			if pc.get('time_limit_h') is not None:
				a = pc.get('time_limit_start')
				used = self.history.open_s(as_mjd(a) if a is not None else None,mjd0).get(p,0.0)
				out[p] = pc['time_limit_h'] * 3600.0 - used
		return out

	def time_left(self):
		"""Per request, the programme's allocation left now (seconds; inf without a limit)."""
		return np.array([self.limit_left[r['programme']] - self.used.get(r['programme'],0.0) if r['programme'] in self.limit_left
						 else np.inf for r in self.requests])

	def night_windows(self,r):
		"""A request limited to named nights ('nights': ['YYYY-MM-DD', ...]) gets those nights as windows."""
		if r.get('nights') and not r.get('windows'):
			r = dict(r,windows=[list(night_bounds(self.tel,n)) for n in r['nights']])
			r['windows'] = [w for w in r['windows'] if w[0] is not None]
		return r

	def set_requests(self,requests):
		"""
		(Re)load the request pool, keeping progress on requests already seen; visibility is recomputed.
		"""
		reqs = [self.night_windows(check(r)) for r in requests if self.tel.name in r.get('telescopes',[self.tel.name])]
		self.requests = reqs
		n, g = len(reqs), self.grid
		nt = len(g.mjd)
		if not n:
			self.alt = self.az = np.zeros((0,nt))
			self.cs = np.zeros((0,nt + 1),dtype=int)
			self.k = np.zeros(0,dtype=int)
			self.cum, self.exps = [], []
			return
		ra, dec = np.zeros((n,nt)), np.zeros((n,nt))
		for i, r in enumerate(reqs):
			ra[i], dec[i] = positions(r,g.mjd)
		# precession to the equinox of the date: the shift at each target's mid-night position
		pr, pd = precess(ra[:,nt // 2],dec[:,nt // 2],g.mid)
		ra = ra + ((pr - ra[:,nt // 2] + 180) % 360 - 180)[:,None]
		dec = dec + (pd - dec[:,nt // 2])[:,None]
		self.alt, self.az = g.altaz(ra,dec)
		self.airmass = 1.0 / np.sin(np.radians(np.clip(self.alt,1,90)))
		lim = lambda key: np.array([r.get(key,getattr(self.tel,key)) for r in reqs],dtype=float)[:,None]
		moon_sep = separation(self.alt,self.az,g.moon_alt[None,:],g.moon_az[None,:])
		# altitude: routine requests above the science limit, targets of opportunity down to the hard limit
		sci = self.tel.science_min_alt_deg or self.tel.min_alt_deg
		amin = np.array([r.get('min_alt_deg',self.tel.min_alt_deg if r.get('too') else sci) for r in reqs],dtype=float)[:,None]
		ok = (self.alt >= amin) & (self.airmass <= lim('max_airmass'))
		ok &= g.sun_alt[None,:] <= lim('sun_max_alt_deg')
		ok &= (moon_sep >= lim('min_moon_deg')) | (g.moon_alt[None,:] < 0)
		ok &= ~in_slit(self.tel,g.moon_alt[None,:],g.moon_az[None,:],g.moon_illum[None,:],self.az)
		for i, r in enumerate(reqs):
			if r.get('windows'):
				w = np.zeros(nt,dtype=bool)
				for a, b in r['windows']:
					w |= (g.mjd >= a) & (g.mjd < b)
				ok[i] &= w
		self.static = ok
		self.cs = np.concatenate([np.zeros((n,1),dtype=int),np.cumsum(ok,axis=1)],axis=1)
		self.cum = [exposure_times(r,self.tel) for r in reqs]
		self.exps = [exposure_list(r) for r in reqs]
		self._cloud_cache = {}
		# longest single exposure each request may take: the telescope's limit and, for a moving target, its trailing limit
		cap = self.tel.max_exptime_s if self.tel.max_exptime_s is not None else np.inf
		self.exp_cap = np.array([min(cap,float(self.tel.max_exptime(r['rate']))) if r.get('rate') and not self.tel.nonsidereal_tracking else cap
								 for r in reqs],dtype=float)
		self.n_exp = np.array([len(e) for e in self.exps])
		self.prio = np.array([r['priority'] for r in reqs])
		# cloud handover (allocate): standby copies wait for cloud that stops the small telescope; handed-over requests
		# leave the small telescope then
		self.standby = np.array([bool(r.get('standby')) for r in reqs])
		self.handover = np.array([bool(r.get('handover')) for r in reqs])
		self._blocked_cache = {}
		self.first_exp = np.array([e[0][1] for e in self.exps])
		self.update_remaining()
		self.created = np.array([r.get('created') or -np.inf for r in reqs],dtype=float)
		self.prog = np.array([r['programme'] for r in reqs])
		self.field_neighbours(reqs,ra[:,nt // 2],dec[:,nt // 2])

	def field_neighbours(self,reqs,ra,dec):
		"""
		Which requests can share a pointing: fixed targets with the same first filter and exposure whose separation in
		RA (times cos dec) and dec both fit in the field side less twice the margin. self.nb (n, n), no self pairs.
		"""
		n = len(reqs)
		self.ra_mid, self.dec_mid = ra, dec
		if not self.tel.fov_deg2:
			self.nb = np.zeros((n,n),dtype=bool)
			self.side = 0.0
			return
		self.side = np.sqrt(self.tel.fov_deg2) - 2 * (self.tel.field_margin_deg or 0.0)
		fixed = np.array(['track' not in r for r in reqs])
		key = np.array([f"{r['exposures'][0]['filter']}|{r['exposures'][0]['exptime']}" for r in reqs])
		dra = np.abs((ra[:,None] - ra[None,:] + 180) % 360 - 180) * np.cos(np.radians(0.5 * (dec[:,None] + dec[None,:])))
		ddec = np.abs(dec[:,None] - dec[None,:])
		self.nb = (dra <= self.side) & (ddec <= self.side) & fixed[:,None] & fixed[None,:] & (key[:,None] == key[None,:])
		np.fill_diagonal(self.nb,False)

	def covers(self,b,eligible):
		"""
		Requests observed with b in one pointing: eligible neighbours added greedily (highest priority first) while
		the set still fits in the field. Returns (indices, pointing ra, dec).
		"""
		members = [b]
		cand = np.where(self.nb[b] & eligible)[0]
		cand = cand[np.argsort(self.prio[cand],kind='stable')]
		ra0, dec0 = self.ra_mid[b], self.dec_mid[b]
		for j in cand:
			ras = np.array([self.ra_mid[k] for k in members + [j]])
			ras = ra0 + ((ras - ra0 + 180) % 360 - 180)
			decs = np.array([self.dec_mid[k] for k in members + [j]])
			if (ras.max() - ras.min()) * np.cos(np.radians(decs.mean())) <= self.side and decs.max() - decs.min() <= self.side:
				members.append(int(j))
		ras = ra0 + ((np.array([self.ra_mid[k] for k in members]) - ra0 + 180) % 360 - 180)
		decs = np.array([self.dec_mid[k] for k in members])
		return members[1:], float(0.5 * (ras.max() + ras.min()) % 360), float(0.5 * (decs.max() + decs.min()))

	def update_remaining(self):
		"""
		Duration, steps, open-shutter time and next exposure of each request's remaining exposures (a visit
		interrupted part-way keeps its good exposures).
		"""
		p = np.array([min(self.progress.get(r['id'],0),self.n_exp[i] - 1) for i, r in enumerate(self.requests)],dtype=int)
		self.p = p
		self.dur = np.array([c[-1] - c[j] for c, j in zip(self.cum,p)])
		self.k = np.ceil(self.dur / self.step_s).astype(int)
		self.open_s = np.array([sum(x[1] for x in e[j:]) for e, j in zip(self.exps,p)])
		self.next_exp = np.array([e[j][1] for e, j in zip(self.exps,p)])

	def remaining(self,r):
		return r['visits'] - self.done.get(r['id'],0)

	def extinction_scale(self,op):
		"""
		Cloud extinction (mag) on each request's line of sight from its opacity (NaN, unknown: 0) and the factor its
		exposure times are lengthened by to keep their S/N: 10^(0.8 x extinction), the sky-limited case (flux down by the
		cloud's transmission, sky unchanged; conservative for bright, source-limited targets).
		"""
		ext = np.where(np.isfinite(op),-2.5 * np.log10(np.clip(1 - np.nan_to_num(op),1e-4,1)),0.0)
		return ext, 10 ** (0.8 * ext)

	def cloud_plan(self,i,ext,cond=None,airmass=None):
		"""
		Request i's exposure time per band under ext mag of cloud and live predicted seeing FWHM (when cond carries a
		seeing nowcast and dispatch.nowcast.resize_exposures is enabled), from the exposure time calculator (exptime.plan)
		for the source dimmed by the cloud at the band's target S/N, within the telescope's exposure limits and a moving
		target's trailing limit. Cached per request, 0.01 mag extinction, 0.02" seeing, and 0.05 airmass.
		"""
		from .exptime import plan, standard
		ncfg = (self.cfg.get('dispatch',{}) or {}).get('nowcast') or {}
		use_see = (not self._projecting) and bool(ncfg.get('resize_exposures',False)) and cond is not None and hasattr(cond,'predicted_fwhm')
		am_use = float(airmass) if (airmass is not None and np.isfinite(airmass)) else 1.2
		eps_key = None
		if use_see and isinstance(getattr(cond,'nowcast',None),dict):
			eps_key = (((cond.nowcast.get('seeing') or {}).get('eps0_zenith_05um_arcsec') or {}).get('p50'))
			if eps_key is not None:
				eps_key = round(float(eps_key),2)
		key = (i,round(float(ext),2),eps_key,round(am_use,2) if eps_key is not None else 1.2)
		if key in self._cloud_cache:
			return self._cloud_cache[key]
		r = self.requests[i]
		pc = self.cfg.get('programmes',{}).get(r['programme'],{})
		out = {}
		for e in r['exposures']:
			b, t = e['filter'], float(e['exptime'])
			model = self.tel.detector and b in self.tel.detector.get('bands',{}) and e.get('snr_target')
			src = r.get('magnitude')
			fwhm_pred = cond.predicted_fwhm(self.tel.name,b,airmass=am_use) if eps_key is not None else None
			if model and (src is not None or pc.get('depth_mag') is not None):
				kw = {'rate': r.get('rate'),'depth_mag': None if src is not None else pc['depth_mag'] + ext}
				if fwhm_pred is not None:
					kw['fwhm_arcsec'] = fwhm_pred
					kw['airmass'] = am_use
				q = plan(self.tel,b,src + ext if src is not None else None,e['snr_target'],**kw)
				# When live seeing is provided, allow exposure resizing up or down on the standard ladder; without seeing, only lengthen under cloud
				ex_t = float(q['exptime']) if fwhm_pred is not None else float(max(q['exptime'],t if ext <= 0 else 0))
				out[b] = {'exptime': ex_t,'snr': q['snr'],'snr_target': e['snr_target'],
						  'basis': 'seeing+calculator' if fwhm_pred is not None else 'calculator','limit': q['limit'],
						  'fwhm_arcsec': round(float(fwhm_pred),2) if fwhm_pred is not None else None}
			else:
				f = t * 10 ** (0.8 * ext)
				st = standard(f,getattr(self.tel,'standard_exptimes_s',None),self.exp_cap[i])   # a standard time, within the cap
				out[b] = {'exptime': float(max(t,st)),'snr': None,'snr_target': e.get('snr_target'),'basis': 'factor',
						  'limit': None if st >= f - 1e-6 else 'cap','fwhm_arcsec': None}
		self._cloud_cache[key] = out
		return out

	def small_blocked(self,i,ext):
		"""
		Whether cloud of ext mag on request i's line of sight stops the small telescope it was allocated to (its own
		telescope for a handed-over request, the one named in a standby copy) reaching the request's S/N in some band
		within that telescope's exposure and trailing limits (exptime.plan on the source dimmed by the cloud), or
		makes the line of sight unusable (max_extinction_mag). False for requests without a handover.
		"""
		r = self.requests[i]
		if r.get('standby'):
			tel, src = self._telescope(r['standby']['for']), r['standby']['request']
		elif r.get('handover'):
			tel, src = self.tel, r
		else:
			return False
		key = (i,round(float(ext),2))
		if key in self._blocked_cache:
			return self._blocked_cache[key]
		from .exptime import plan
		out = self.max_ext is not None and ext > self.max_ext
		pc = self.cfg.get('programmes',{}).get(src.get('programme',r['programme']),{})
		for e in src.get('exposures',[]):
			b, target = e['filter'], e.get('snr_target')
			mag = src.get('magnitude')
			if out or not (tel.detector and b in tel.detector.get('bands',{}) and target) or (mag is None and pc.get('depth_mag') is None):
				continue
			q = plan(tel,b,mag + ext if mag is not None else None,target,rate=src.get('rate'),
					 depth_mag=None if mag is not None else pc['depth_mag'] + ext)
			out = q['snr'] is not None and q['snr'] < target - 1e-6
		self._blocked_cache[key] = out
		return out

	def reaches(self,i,ext):
		"""
		Whether this telescope reaches request i's S/N in every band through ext mag of cloud (cloud_plan); a band
		without a detector model or S/N target falls back to the max_extinction_mag limit.
		"""
		cp = self.cloud_plan(i,ext)
		ok = True
		for b in cp.values():
			if b['snr'] is None or b['snr_target'] is None:
				ok &= self.max_ext is None or ext <= self.max_ext
			else:
				ok &= b['snr'] >= b['snr_target'] - 1e-6
		return bool(ok)

	def _telescope(self,name):
		if not hasattr(self,'_tels'):
			self._tels = {}
		if name not in self._tels:
			self._tels[name] = Telescope(name)
		return self._tels[name]

	def cloud_times(self,i,ext,cond=None,airmass=None):
		"""Request i's remaining exposures as (filter, exptime) under ext mag of cloud and live seeing (cloud_plan)."""
		cp = self.cloud_plan(i,ext,cond=cond,airmass=airmass)
		return [(f,cp[f]['exptime'] if f in cp else t) for f, t in self.exps[i][self.p[i]:]]

	def aurora_mask(self,alt,az,cond):
		"""Boolean mask of lines of sight inside an active southern auroral avoidance zone, and whether ToOs are exempt."""
		z = cond.aurora_avoid_zone() if hasattr(cond,'aurora_avoid_zone') else None
		if z is None:
			return np.zeros(np.shape(alt),dtype=bool), True
		az0, az1, max_alt = z['az_min_deg'], z['az_max_deg'], z['max_alt_deg']
		in_az = ((az >= az0) & (az <= az1)) if az0 <= az1 else ((az >= az0) | (az <= az1))
		return (in_az & (alt < max_alt)), bool(z.get('allow_too',True))

	def candidates(self,mjd,cond,exclude=()):
		"""
		Feasibility and merit of every request at mjd under the conditions. Returns (feasible, merit, info).
		"""
		n = len(self.requests)
		if not n:
			return np.zeros(0,dtype=bool), np.zeros(0), {}
		g = self.grid
		i = g.index(mjd)
		nt = len(g.mjd)
		alt, az = self.alt[:,i], self.az[:,i]
		op = cond.opacity(alt,az)
		ext, scale = self.extinction_scale(op)
		clear_now = ext <= self.max_ext if self.max_ext is not None else ~(op >= self.clear)   # unknown does not hold a block back
		# a standby copy (cloud handover) is for cloud heavier than the small telescope works through: usable while this
		# telescope still reaches its S/N (exposure time calculator), not up to max_extinction_mag
		if self.standby.any():
			clear_now = clear_now | np.array([bool(self.standby[j]) and self.reaches(j,ext[j]) for j in range(n)])
		# exposures resized under thin cloud or live predicted seeing by the exposure time calculator
		ncfg = (self.cfg.get('dispatch',{}) or {}).get('nowcast') or {}
		has_see = (not self._projecting) and bool(ncfg.get('resize_exposures',False)) and hasattr(cond,'predicted_fwhm') and isinstance(getattr(cond,'nowcast',None),dict) and bool(((cond.nowcast.get('seeing') or {}).get('eps0_zenith_05um_arcsec') or {}).get('p50'))
		thin = clear_now & ((ext >= 0.005) | has_see)
		am_i = self.airmass[:,i]
		if np.any(thin):
			open_c = np.array([sum(t for _, t in self.cloud_times(j,ext[j],cond=cond,airmass=am_i[j])) if thin[j] else self.open_s[j] for j in range(n)])
		else:
			open_c = self.open_s
		dur = self.dur + (open_c - self.open_s)
		k = np.ceil(dur / self.step_s).astype(int)
		end = np.minimum(i + k,nt)
		fits = (i + k <= nt) & (self.cs[np.arange(n),end] - self.cs[:,i] == k)
		active = np.array([self.remaining(r) > 0 and r['id'] not in exclude for r in self.requests])
		active &= self.created <= (mjd if self.known_mjd is None else min(mjd,self.known_mjd))
		cad = np.array([r.get('cadence_s') or 0 for r in self.requests],dtype=float)
		lastv = np.array([self.last.get(r['id'],-np.inf) for r in self.requests])
		active &= (mjd - lastv) * DAY >= cad
		if self.standby.any() or self.handover.any():
			blocked = np.array([self.small_blocked(j,ext[j]) if (self.standby[j] or self.handover[j]) else False for j in range(n)])
			active &= ~(self.standby & ~blocked)   # a standby copy only while the cloud stops the small telescope
			active &= ~(self.handover & blocked)   # which then leaves the request to the large one
		cm = cond.clear_minutes(alt,az)
		p_clear = cond.clear_probability(alt,az,dur) if hasattr(cond,'clear_probability') else np.where(np.isfinite(cm),np.clip(cm * 60.0 / np.maximum(dur,1),0,1),1.0)
		p_wx = cond.closure_survival(self.tel.name,dur) if (not self._projecting and hasattr(cond,'closure_survival')) else np.ones(n)
		gate = self.cfg.get('dispatch',{}).get('forecast_gate','exposure+readout')
		need = {'exposure+readout': self.next_exp * scale + self.tel.readout_s,'exposure': self.next_exp * scale,'none': np.zeros_like(self.next_exp)}[gate]
		next_ok = ~(cm * 60.0 < need)   # forecast clear long enough (or no forecast)
		min_p_clear = float(ncfg.get('min_clear_survival_prob',0.0))
		if min_p_clear > 0.0 and not self._projecting:
			next_ok &= (p_clear >= min_p_clear)
		feasible = fits & active & clear_now & next_ok & cond.open
		in_aurora, allow_too = self.aurora_mask(alt,az,cond)
		iprio = self.cfg.get('dispatch',{}).get('interrupt_priority',0)
		aurora_blocked = in_aurora & (~(self.prio <= iprio) if allow_too else True)
		feasible &= ~aurora_blocked
		imm_reason = None
		if not self._projecting and hasattr(cond,'imminent_closure_reason') and ncfg.get('enabled',True):
			imm_reason = cond.imminent_closure_reason(
				self.tel.name,
				rain_hold_p5=float(ncfg.get('rain_hold_p5',0.75)),
				wind_hold_p5=float(ncfg.get('wind_hold_p5',0.80)),
			)
		nowcast_blocked = np.zeros(n,dtype=bool)
		if imm_reason is not None:
			allow_imm_too = bool(ncfg.get('allow_too_under_imminent_wind',False))
			nowcast_blocked = ~(self.prio <= iprio) if allow_imm_too else np.ones(n,dtype=bool)
			feasible &= ~nowcast_blocked
		slew = self.tel.slew_time(self.pointing[0],self.pointing[1],alt,az)
		fchange = np.array([self.tel.filter_time(self.filter,e[j][0]) for e, j in zip(self.exps,self.p)])
		over = slew + fchange
		feasible &= mjd + (over + dur) / DAY <= self.mjd1   # the whole block, with its set-up, ends by the end of the night
		feasible &= open_c <= self.time_left()   # a programme with a time limit starts only blocks its allocation covers
		eff = self.open_s / (dur + over)   # useful time: the clear-sky equivalent of the exposures
		left = (self.cs[:,-1] - self.cs[:,i]) * self.step_s
		urg = np.clip(dur / np.maximum(left,self.step_s),0,1)
		share, weight, cadw = self.programme_weights(mjd)
		pw = self.priority_weights()
		ww = self.window_weights()
		eligible = active & (self.p == 0) & clear_now   # neighbours that still need a whole visit
		n_extra = (self.nb & eligible[None,:]).sum(axis=1) if len(self.nb) else np.zeros(n)
		merit = p_clear * p_wx * eff * (1 + urg) / self.airmass[:,i] * share * weight * cadw * pw * ww * (1 + n_extra)
		self._eligible = eligible
		info = {'opacity': op,'extinction_mag': ext,'exp_scale': scale,'duration_s': dur,'clear_min': cm,'p_clear': p_clear,
				'p_weather_survive': p_wx,'overhead_s': over,'urgency': urg,'alt': alt,'az': az,'airmass': am_i,
				'share': share,'weight': weight,'cadence_weight': cadw,'priority_weight': pw,'window_weight': ww,
				'aurora_blocked': aurora_blocked,'nowcast_hold_reason': imm_reason,'cond': cond,'has_seeing': has_see}
		return feasible, merit, info

	def later_nights(self):
		"""
		Per request, the number of later nights its observing windows still reach (0: tonight is its last night);
		NaN for requests without windows.
		"""
		out = np.full(len(self.requests),np.nan)
		for j, r in enumerate(self.requests):
			if r.get('windows'):
				end = max(b for _, b in r['windows'])
				out[j] = max(0.0,np.ceil(end - self.mjd1 - 1e-6))   # counted in days after tonight
		return out

	def window_weights(self):
		"""
		Last-chance weight for requests with observing windows: window_max / (1 + the number of later nights the
		window still reaches), at least 1. A request that can only be observed tonight gets window_max (and is chosen
		ahead of the merit ranking, see best()); one with no window, or with many nights left, gets 1.
		"""
		wmax = self.cfg.get('dispatch',{}).get('window_max',3.0)
		later = self.later_nights()
		return np.where(np.isfinite(later),np.maximum(1.0,wmax / (1.0 + np.nan_to_num(later))),1.0)

	def priority_weights(self):
		"""
		Priority as a merit weight: priority^-priority_exponent for priorities above interrupt_priority (lower
		priority numbers weigh more); targets of opportunity get 1 (they are chosen first in best()).
		"""
		d = self.cfg.get('dispatch',{})
		p = self.prio.astype(float)
		return np.where(p > d.get('interrupt_priority',0),np.maximum(p,1.0)**-d.get('priority_exponent',1.0),1.0)

	def programme_weights(self,mjd):
		"""
		Per request: (share, weight, cadence weight).
		share: the programme's target share over its delivered share of good open-shutter time in the last
		history_window_days nights plus tonight, to the power share_exponent, clipped to share_clip (1 without a
		target share or before any time is delivered).
		weight: the programme's fixed weight (1 if not set).
		cadence weight: for targets with a target_cadence_days (request, else programme), the time since the last
		successful visit (earlier nights or tonight) over that cadence, to the power cadence_gamma, between 1 and
		cadence_max (never observed: cadence_max). Overdue targets are raised; nothing is lowered below 1.
		"""
		d = self.cfg.get('dispatch',{})
		progs = self.cfg.get('programmes',{})
		n = len(self.requests)
		used = dict(self.hist_used)
		for p, v in self.used.items():
			used[p] = used.get(p,0.0) + v
		# unscheduled programmes (engineering) are booked but kept out of the share balance between programmes
		tot = sum(v for p, v in used.items() if progs.get(p,{}).get('scheduled',True))
		lo, hi = d.get('share_clip',[0.25,4.0])
		cmax, gam = d.get('cadence_max',3.0), d.get('cadence_gamma',1.0)
		share, weight, cadw = np.ones(n), np.ones(n), np.ones(n)
		for j, r in enumerate(self.requests):
			pc = progs.get(r['programme'],{})
			s = pc.get('share')
			if s and tot > 0:
				share[j] = np.clip((s / max(used.get(r['programme'],0.0) / tot,1e-6))**d.get('share_exponent',1.0),lo,hi)
			weight[j] = pc.get('weight') or 1.0
			T = r.get('target_cadence_days',pc.get('target_cadence_days'))
			if T:
				k = target_key(r)
				last = max(self.last_key.get(k,-np.inf),self.hist_last.get(k,-np.inf))
				cadw[j] = cmax if not np.isfinite(last) else np.clip(((mjd - last) / T)**gam,1.0,cmax)
		return share, weight, cadw

	def best(self,mjd,cond,exclude=()):
		"""
		Index of the request to start at mjd, or None.
		"""
		f, m, info = self.candidates(mjd,cond,exclude)
		if not f.any():
			return None, info
		# targets of opportunity (interrupt_priority) come first; all other priorities compete through their
		# priority weight in the merit (priority_weights)
		# then requests on the last night of their observing window that are in clear sky now (feasible includes
		# clear_now), ahead of every other request whatever its merit (last_night_first)
		d = self.cfg.get('dispatch',{})
		too = self.prio <= d.get('interrupt_priority',0)
		last = (self.later_nights() == 0) & bool(d.get('last_night_first',True))
		for tier in (f & too,f & last & ~too,f & ~too):
			if tier.any():
				pick = tier
				break
		return int(np.argmax(np.where(pick,m,-np.inf))), info

	def evaluate_satellites(self,blk):
		"""
		Check sunlit satellite crossings across a planned block's FoV and exposures. Attaches
		possible_satellite_contamination, satellite_crossings, satellite_avoided, and satellite_hold_s to blk, and
		returns the check dict (with 'blocked' True when avoidance is on and a bright streak cannot be cleared by a short
		shutter hold).
		"""
		scfg = (self.cfg.get('dispatch',{}) or {}).get('satellites') or {}
		if self.sat_catalog is None or not scfg.get('enabled',True):
			blk.update(possible_satellite_contamination=False,satellite_crossings=[],satellite_avoided=[],satellite_hold_s=0.0)
			return {'blocked': False,'hold_s': 0.0}
		from .satellites import check_block_satellites
		r = self.requests[blk['i']]
		mjd_open = blk['start_mjd'] + blk['overhead_s'] / DAY
		if blk.get('pointing') and blk['pointing'][0] is not None:
			ra_deg, dec_deg = float(blk['pointing'][0]), float(blk['pointing'][1])
		else:
			ra_deg, dec_deg = (float(x[0]) for x in positions(r,[mjd_open]))
		rate_ra_s = rate_dec_s = 0.0
		ambush = (r.get('meta') or {}).get('tracking_strategy') == 'sidereal_ambush'
		if 'track' in r and not ambush and self.tel.nonsidereal_tracking:
			ra1, dec1 = (float(x[0]) for x in positions(r,[mjd_open + 60.0 / DAY]))
			rate_ra_s = ((ra1 - ra_deg + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec_deg)) * 3600.0 / 60.0
			rate_dec_s = (dec1 - dec_deg) * 3600.0 / 60.0
		excl_nid = (r.get('meta') or {}).get('norad_id')
		avoid_on = bool(scfg.get('avoid',True))
		max_hold = float(scfg.get('max_hold_s',25.0)) if avoid_on else 0.0
		res = check_block_satellites(
			self.sat_catalog,self.tel,ra_deg,dec_deg,mjd_open,blk['exposures'],
			avoid_snr=float(scfg.get('avoid_streak_snr',50.0)),
			flag_snr=float(scfg.get('flag_streak_snr',0.25)),
			record_all_sunlit=bool(scfg.get('record_all_sunlit',True)),
			margin_deg=float(scfg.get('margin_deg',0.08)),
			max_hold_s=max_hold,
			target_rate_ra_s=rate_ra_s,target_rate_dec_s=rate_dec_s,
			exclude_norad=excl_nid
		)
		if res['blocked'] and avoid_on:   # flagged but not held: no short hold clears it
			blk.update(possible_satellite_contamination=True,satellite_crossings=res['all_crossings'],
					   satellite_avoided=res.get('avoided_crossings',[]),satellite_hold_s=0.0)
			return res
		hold = float(res['hold_s']) if avoid_on else 0.0
		if hold > 0.0:
			blk['overhead_s'] = float(blk['overhead_s']) + hold
		blk.update(
			possible_satellite_contamination=bool(res['possible_satellite_contamination']),
			satellite_crossings=res['all_crossings'],
			satellite_avoided=res.get('avoided_crossings',[]),
			satellite_hold_s=hold
		)
		return dict(res,blocked=False)

	def _select_block(self,mjd,cond,exclude=(),only_prio=None):
		"""
		Pick the highest-ranked feasible block at mjd, skipping candidates blocked by an unavoidable bright satellite
		streak (up to 8 candidates) when live satellite avoidance is active. Returns (block_or_None, info, sat_blocked).
		"""
		excl = set(exclude)
		sat_blocked = False
		last_info = {}
		for _ in range(8):
			b, info = self.best(mjd,cond,exclude=excl)
			last_info = info
			if b is None:
				break
			if only_prio is not None and self.prio[b] != only_prio:
				return None, info, False
			blk = self.block(b,mjd,info)
			if self._projecting:
				blk.setdefault('possible_aurora_illumination',False)
				blk.setdefault('aurora_illumination',None)
			else:
				aur_flag, aur_info = cond.aurora_illumination_at(blk.get('alt'),blk.get('az')) if hasattr(cond,'aurora_illumination_at') else (False,None)
				blk['possible_aurora_illumination'] = bool(aur_flag)
				blk['aurora_illumination'] = aur_info
			if self._projecting or self.sat_catalog is None:
				blk.setdefault('possible_satellite_contamination',False)
				blk.setdefault('satellite_crossings',[])
				blk.setdefault('satellite_avoided',[])
				blk.setdefault('satellite_hold_s',0.0)
				return blk, info, False
			res = self.evaluate_satellites(blk)
			if not res.get('blocked'):
				return blk, info, sat_blocked
			sat_blocked = True
			excl.add(self.requests[b]['id'])
		return None, last_info, sat_blocked

	def decide(self,mjd,cond,current=None):
		"""
		The decision at mjd: 'close' (weather), 'continue' the current block, 'abort' it (cloud or southern aurora on
		the target), 'interrupt' it for a target of opportunity, 'start' a block, or 'idle'. current: the running block
		as returned by a previous 'start' (with its index 'i'), or None.
		"""
		if not cond.open:
			return {'action': 'close','reasons': cond.reasons}
		if not len(self.grid.mjd) or mjd < self.grid.mjd[0] or mjd >= self.mjd1:
			return {'action': 'idle','reason': 'outside the night (Sun above the telescope limit)'}
		if current is not None:
			j = current['i']
			k_idx = self.grid.index(mjd)
			op = cond.opacity(self.alt[j:j + 1,k_idx],self.az[j:j + 1,k_idx])
			ext = float(self.extinction_scale(op)[0][0])
			if self.cfg.get('dispatch',{}).get('complete_full_block',True):
				if self.abort_ext is not None and ext >= self.abort_ext and not (self.standby[j] and self.reaches(j,ext)):
					return {'action': 'abort','reason': f'cloud on target ({ext:.2f} mag extinction, completely clouded out)'}
				return {'action': 'continue'}
			if self.standby[j]:
				if not self.reaches(j,ext):
					return {'action': 'abort','reason': f"cloud too thick for the target's S/N ({ext:.2f} mag extinction)"}
			elif (ext > self.max_ext) if self.max_ext is not None else (op[0] >= self.clear):
				return {'action': 'abort','reason': f'cloud on target ({ext:.2f} mag extinction)'}
			if self.handover[j] and self.small_blocked(j,ext):
				return {'action': 'abort','reason': f"cloud too thick for the target's S/N ({ext:.2f} mag extinction): handed to {self.requests[j]['handover']}"}
			in_aur, allow_too = self.aurora_mask(self.alt[j:j + 1,k_idx],self.az[j:j + 1,k_idx],cond)
			iprio = self.cfg.get('dispatch',{}).get('interrupt_priority',0)
			if in_aur[0] and not (allow_too and self.prio[j] <= iprio):
				return {'action': 'abort','reason': f'aurora in southern sky (alt {self.alt[j,k_idx]:.0f} deg, az {self.az[j,k_idx]:.0f} deg)'}
			if self.prio[j] != 0:
				blk_too, _, _ = self._select_block(mjd,cond,exclude=(self.requests[j]['id'],),only_prio=0)
				if blk_too is not None:
					return dict(blk_too,action='interrupt',reason=f"target of opportunity {blk_too['name']}")
			return {'action': 'continue'}
		blk, info, sat_blocked = self._select_block(mjd,cond)
		if blk is None:
			if sat_blocked:
				return {'action': 'idle','reason': 'bright satellite crossing observable target field'}
			if not self._projecting:
				from .conditions import Conditions
				if info.get('nowcast_hold_reason'):
					if self.best(mjd,Conditions(True,[],cond.sky,cond.weather,cond.utc_s,aurora=getattr(cond,'aurora',None),nowcast=None))[0] is not None:
						return {'action': 'idle','reason': info['nowcast_hold_reason']}
				if hasattr(cond,'aurora_avoid_zone') and cond.aurora_avoid_zone() is not None:
					if self.best(mjd,Conditions(True,[],cond.sky,cond.weather,cond.utc_s,aurora=None))[0] is not None:
						return {'action': 'idle','reason': 'aurora active: observable targets in southern avoidance zone'}
				if cond.sky is not None:   # would a clear sky have given a target? then cloud keeps it idle
					if self.best(mjd,Conditions(True,[],None,cond.weather,cond.utc_s,aurora=getattr(cond,'aurora',None)))[0] is not None:
						return {'action': 'idle','reason': 'cloud over every observable target'}
			return {'action': 'idle'}
		return dict(blk,action='start')

	def block(self,b,mjd,info):
		r = self.requests[b]
		cov, pra, pdec = self.covers(b,getattr(self,'_eligible',np.zeros(len(self.requests),dtype=bool))) if self.p[b] == 0 else ([],None,None)
		am_b = float(info['airmass'][b]) if 'airmass' in info else None
		return {'covers': [self.requests[j]['id'] for j in cov],'pointing': [pra,pdec],'i': b,'id': r['id'],'name': r['name'],'programme': r['programme'],'priority': int(r['priority']),
				'start_mjd': mjd,'overhead_s': float(info['overhead_s'][b]),'duration_s': float(info['duration_s'][b]) if 'duration_s' in info else float(self.dur[b]),
				**self.cloud_fields(b,float(info['extinction_mag'][b]) if 'extinction_mag' in info else 0.0,cond=info.get('cond'),airmass=am_b,has_seeing=bool(info.get('has_seeing'))),
				'alt': float(info['alt'][b]),'az': float(info['az'][b]),
				'p_clear': float(info['p_clear'][b]),'p_weather_survive': float(info['p_weather_survive'][b]) if 'p_weather_survive' in info else 1.0,
				'urgency': float(info['urgency'][b])}

	def cloud_fields(self,b,ext,cond=None,airmass=None,has_seeing=False):
		"""The block's exposures under ext mag of cloud and live predicted seeing: cloud_ext_mag, exp_scale (the ratio of the
		open-shutter time to the clear-sky plan) and cloud_plan (per band: exposure, predicted S/N, target, basis, fwhm_arcsec)."""
		clear = self.exps[b][self.p[b]:]
		if ext < 0.005 and not has_seeing:
			return {'exposures': clear,'cloud_ext_mag': float(ext),'exp_scale': 1.0,'cloud_plan': None}
		ex = self.cloud_times(b,ext,cond=cond,airmass=airmass)
		cp = self.cloud_plan(b,ext,cond=cond,airmass=airmass)
		if ext < 0.005 and ex == clear:
			return {'exposures': clear,'cloud_ext_mag': float(ext),'exp_scale': 1.0,'cloud_plan': cp}
		return {'exposures': ex,'cloud_ext_mag': float(ext),'exp_scale': sum(t for _, t in ex) / max(sum(t for _, t in clear),1e-9),
				'cloud_plan': cp}

	def record(self,blk,end_mjd,n_done,status,n_good=None,good_s=None):
		"""
		Book a block: its good exposures (n_good, default all n_done) add to the request's progress; when every
		exposure of the request is in, the visit counts. The good exposures' open-shutter time is the programme's
		successful observing time; the block goes into the observing record (not for projections).
		"""
		r = self.requests[blk['i']]
		exps = blk['exposures'][:n_done]
		got = n_done if n_good is None else n_good
		if good_s is None:   # without the telescope's report: the block's exposure times pro rata
			good_s = sum(e[1] for e in exps) * (got / n_done if n_done else 0)
		self.used[r['programme']] = self.used.get(r['programme'],0) + good_s
		crossings = [c for c in (blk.get('satellite_crossings') or []) if int(c.get('exposure',1)) <= max(int(n_done),0)]
		contam = len(crossings) > 0
		hold_s = float(blk.get('satellite_hold_s') or 0.0)
		avoided = list(blk.get('satellite_avoided') or [])
		aur_contam = bool(blk.get('possible_aurora_illumination')) and int(n_done) > 0
		aur_info = blk.get('aurora_illumination') if aur_contam else None
		if not self._projecting:
			hrec = {'kind': 'block','mjd': float(end_mjd),'start_mjd': float(blk['start_mjd']),'telescope': self.tel.name,
					'programme': r['programme'],'key': target_key(r),'id': r['id'],'name': r['name'],'status': status,
					'n_exp': int(n_done),'n_good': int(got),'open_s': float(good_s),
					'elapsed_s': float((end_mjd - blk['start_mjd']) * DAY)}
			if contam or hold_s > 0 or avoided:
				hrec.update(possible_satellite_contamination=contam,satellite_crossings=crossings,satellite_hold_s=hold_s)
			if aur_contam:
				hrec.update(possible_aurora_illumination=True,aurora_illumination=aur_info)
			self.history.add(hrec)
		self.progress[r['id']] = self.progress.get(r['id'],0) + got
		if self.progress[r['id']] >= self.n_exp[blk['i']]:
			self.done[r['id']] = self.done.get(r['id'],0) + 1
			self.last[r['id']] = end_mjd
			self.progress[r['id']] = 0
			self.visit_done(r,end_mjd,got)
		if blk.get('covers'):   # requests in the same field get the same exposures
			ids = [q['id'] for q in self.requests]
			for cid in blk['covers']:
				if cid not in ids:
					continue
				j = ids.index(cid)
				self.progress[cid] = min(self.n_exp[j],self.progress.get(cid,0) + got)
				if self.progress[cid] >= self.n_exp[j]:
					self.done[cid] = self.done.get(cid,0) + 1
					self.last[cid] = end_mjd
					self.progress[cid] = 0
					self.visit_done(self.requests[j],end_mjd,got)   # time is charged to the observed request
		self.update_remaining()
		self.pointing = (blk['alt'],blk['az'])
		if exps:
			self.filter = exps[-1][0]
		self.log.append({'id': r['id'],'name': r['name'],'programme': r['programme'],'priority': int(r['priority']),
						 'start_mjd': blk['start_mjd'],'end_mjd': end_mjd,'n_exp': n_done,'n_good': got,'open_s': sum(e[1] for e in exps),'good_s': good_s,
						 'status': status,'visits_done': self.done.get(r['id'],0),
						 'possible_satellite_contamination': contam,'satellite_crossings': crossings,
						 'satellite_hold_s': hold_s,'satellite_avoided': avoided,
						 'possible_aurora_illumination': aur_contam,'aurora_illumination': aur_info})

	def visit_done(self,r,end_mjd,n_good):
		"""A successful visit: tonight's cadence state, and the history unless this is a projection."""
		k = target_key(r)
		self.last_key[k] = end_mjd
		if not self._projecting:
			self.history.add({'kind': 'visit','mjd': float(end_mjd),'programme': r['programme'],'key': k,'id': r['id'],'name': r['name'],
							  'n_good': int(n_good),'telescope': self.tel.name})

	def project(self,mjd,current=None):
		"""
		The rest of the night if it stays open and clear: list of {start_mjd, end_mjd, name, programme, priority},
		from a copy of the progress (the dispatcher's own state is unchanged). Only requests known at mjd are used.
		"""
		keep = (dict(self.done),dict(self.last),dict(self.used),self.pointing,self.filter,list(self.log),dict(self.progress),dict(self.last_key))
		self.known_mjd = mjd
		self._projecting = True
		out = []
		t = mjd
		if current is not None:
			t = max(t,current['start_mjd'] + (current['overhead_s'] + current['duration_s']) / DAY)
			self.record(current,t,len(current['exposures']),'done')
		cond = assumed_clear()
		while t < self.mjd1:
			d = self.decide(t,cond)
			if d['action'] != 'start':
				t += self.step_s / DAY
				continue
			e = t + (d['overhead_s'] + d['duration_s']) / DAY
			out.append({'start_mjd': t + d['overhead_s'] / DAY,'end_mjd': e,'name': d['name'],'programme': d['programme'],
						'priority': d['priority'],'id': d['id']})
			self.record(d,e,len(d['exposures']),'done')
			t = e
		self.done, self.last, self.used, self.pointing, self.filter, self.log, self.progress, self.last_key = keep
		self.update_remaining()
		self.known_mjd = None
		self._projecting = False
		return out
