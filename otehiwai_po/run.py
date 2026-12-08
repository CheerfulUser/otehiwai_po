"""
Live dispatch (stage 2, the server at MJO): every `every` seconds reads the request pool, the live weather and
cloud (conditions.live_conditions) and the executor's report, decides, and writes dispatch_<telescope>.json (the
decision, the block, the conditions and the projected rest of the night) and appends to dispatch_<telescope>.jsonl.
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
from .conditions import live_conditions, utc_seconds, last_exceeded_from_history, over_wind
from .dispatch import Dispatcher, DAY
from .history import History


def standdowns(cfg):
	return {'rain': cfg.get('rain_standdown_s',0),'wind': cfg.get('wind_standdown_s',0)}


def iso(mjd):
	return Time(mjd,format='mjd').isot[:19] + 'Z'


def write_json(path,obj):
	json.dump(obj,open(path + '.tmp','w'),indent=1)
	os.replace(path + '.tmp',path)


class Runner():
	def __init__(self,telescope,pool_path,viewer,out,history=None):
		self.tel = Telescope(telescope)
		self.cfg = load_config('programmes.json')
		self.pool_path, self.viewer, self.out = pool_path, viewer, out
		os.makedirs(out,exist_ok=True)
		self.state_path = os.path.join(out,f'state_{self.tel.name}.json')
		self.history_path = history or os.path.join(out,'history.jsonl')   # observing record, shared by the telescopes
		self.dsp = None
		self.pool_mjd = None
		self.date = None
		self.current = None
		self.last = None

	def update_last(self,now_s):
		"""
		When rain and wind over the limits were last seen: from the live state, seeded from the site monitor history.
		"""
		if self.last is None:
			self.last = last_exceeded_from_history(os.path.join(self.viewer,'history'),now_s,self.tel.closure)
		try:
			w = json.load(open(os.path.join(self.viewer,'weather_state.json')))
			t = utc_seconds(w['updated_utc'])
		except (OSError,ValueError,KeyError):
			return
		if (w.get('rain_rate_mm_h') or 0) > 0:
			self.last['rain'] = max(self.last.get('rain') or 0,t)
		if over_wind(w,self.tel.closure):
			self.last['wind'] = max(self.last.get('wind') or 0,t)

	def load(self):
		"""
		(Re)builds the dispatcher when the pool changes or a new night starts; keeps tonight's progress.
		"""
		p = json.load(open(self.pool_path))
		if self.dsp is not None and p['built_mjd'] == self.pool_mjd and p['date'] == self.date:
			return
		m0, m1 = p['night_mjd']
		if self.dsp is None or p['date'] != self.date:
			self.dsp = Dispatcher(self.tel,p['requests'],m0,m1,self.cfg,history=History(self.history_path))
			self.restore(p['date'])
		else:
			self.dsp.set_requests(p['requests'])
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
		if s.get('date') != date:
			return
		d = self.dsp
		d.done, d.last, d.used, d.log = s['done'],s['last'],s['used'],s['log']
		d.progress = s.get('progress',{})
		d.update_remaining()
		d.pointing, d.filter = tuple(s['pointing']), s['filter']
		self.current = s.get('current')
		self.last = s.get('last_exceeded')
		if self.current is not None:
			ids = [r['id'] for r in d.requests]
			self.current['i'] = ids.index(self.current['id']) if self.current['id'] in ids else None
			if self.current['i'] is None:
				self.current = None

	def save(self):
		d = self.dsp
		write_json(self.state_path,{'date': self.date,'done': d.done,'progress': d.progress,'last': d.last,'used': d.used,'log': d.log,
									'pointing': list(d.pointing),'filter': d.filter,'current': self.current,
									'last_exceeded': self.last})

	def executor(self,mjd):
		"""
		The running block's progress: the executor's report, or the planned end in advisory mode. Returns
		'running', or ('done'|'aborted', n_exp).
		"""
		c = self.current
		p = os.path.join(self.out,f'executor_{self.tel.name}.json')
		if os.path.exists(p):
			e = json.load(open(p))
			if e.get('id') == c['id'] and e.get('status') in ('done','aborted'):
				return e['status'], int(e.get('n_exp',0))
			if e.get('id') == c['id']:
				return 'running'
		end = c['start_mjd'] + (c['overhead_s'] + c['duration_s']) / DAY
		return ('done',len(c['exposures'])) if mjd >= end else 'running'

	def step(self,now_s=None):
		now_s = now_s or time.time()
		mjd = Time(now_s,format='unix').mjd
		self.load()
		d = self.dsp
		self.update_last(now_s)
		cond = live_conditions(self.viewer,self.tel.closure,now_s,**{k: self.cfg['dispatch'][k] for k in ('weather_max_age_s','sky_max_age_s')},
							   clear=d.clear,last=self.last,standdown=standdowns(self.cfg))
		if self.current is not None:
			st = self.executor(mjd)
			if st != 'running':
				d.record(self.current,mjd,st[1],st[0])
				self.current = None
		dec = d.decide(mjd,cond,self.current)
		if dec['action'] in ('close','abort','interrupt') and self.current is not None:
			done_exp = self.exposures_done(mjd)
			d.record(self.current,mjd,done_exp,'aborted')
			self.current = None
		if dec['action'] in ('start','interrupt'):
			self.current = {k: v for k, v in dec.items() if k not in ('action','reason')}
		queue = d.project(mjd,self.current)
		out = {'utc': iso(mjd),'telescope': self.tel.name,'action': dec['action'],
			   'reason': dec.get('reason') or dec.get('reasons'),'block': self.current and dict(self.current,start_utc=iso(self.current['start_mjd'])),
			   'conditions': cond.summary(),'queue': [dict(q,start_utc=iso(q['start_mjd']),end_utc=iso(q['end_mjd'])) for q in queue],
			   'tonight': d.log,'used_s': d.used,'pool_built_utc': iso(self.pool_mjd)}
		write_json(os.path.join(self.out,f'dispatch_{self.tel.name}.json'),out)
		with open(os.path.join(self.out,f'dispatch_{self.tel.name}.jsonl'),'a') as f:
			f.write(json.dumps({k: out[k] for k in ('utc','action','reason')} | {'block': self.current and self.current['id']}) + '\n')
		self.save()
		return out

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
	ap.add_argument('--every',type=float,default=0,help='seconds between decisions; 0 runs once')
	a = ap.parse_args()
	r = Runner(a.telescope,a.pool,a.viewer,a.out,a.history)
	while True:
		t = time.time()
		o = r.step()
		print(o['utc'],o['action'],o['block'] and o['block']['name'],len(o['queue']),'queued',flush=True)
		if not a.every:
			break
		time.sleep(max(0,a.every - (time.time() - t)))


if __name__ == '__main__':
	main()
