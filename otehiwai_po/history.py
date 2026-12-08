"""
Observing record across nights: the time ledger and the successful visits, for programme bookkeeping, fair share,
time limits and cadence.

One JSON line per record, two kinds:
	block: every block observed (kind 'block'): mjd (end), start_mjd, telescope, programme, key, id, name, status,
		n_exp (exposures taken), n_good, open_s (good open-shutter seconds: the programme's successful observing
		time) and elapsed_s (start of set-up to end of the last readout).
	visit: a completed visit (kind 'visit'; records without a kind are visits), when all its exposures are good, as the
		Dispatcher counts completion: mjd (end), telescope, programme, key (programme and target name, stable from
		night to night), id, name, n_good.
The Dispatcher reads it at the start of a night and appends to it as blocks end. Projections write nothing.
"""
import argparse
import json
import os


def target_key(r):
	return f"{r['programme']}:{r['name']}"


def kind(r):
	return r.get('kind','visit')


class History():
	def __init__(self,path=None,records=None):
		"""
		Records from path (JSON lines; created on the first add) and/or records; path None keeps them in memory.
		"""
		self.path = path
		self.records = list(records or [])
		self._offset = 0
		if path and os.path.exists(path):
			with open(path) as f:
				self.records += [json.loads(l) for l in f if l.strip()]
				self._offset = f.tell()

	def refresh(self,skip_telescope=None):
		"""
		Records appended to the file since it was last read (by another telescope's runner sharing it), added here and
		returned; records of skip_telescope (this runner's own, already held) are passed over. A partly written last
		line is left for the next refresh.
		"""
		if not self.path or not os.path.exists(self.path):
			return []
		new = []
		with open(self.path) as f:
			f.seek(self._offset)
			for line in iter(f.readline,''):
				if not line.endswith('\n'):
					break
				self._offset = f.tell()
				if line.strip():
					r = json.loads(line)
					if skip_telescope is None or r.get('telescope') != skip_telescope:
						new.append(r)
		self.records += new
		return new

	def add(self,rec):
		self.records.append(rec)
		if self.path:
			with open(self.path,'a') as f:
				f.write(json.dumps(rec) + '\n')

	def select(self,k,mjd0=None,mjd1=None,telescope=None):
		"""Records of kind k ending in [mjd0, mjd1) (open ends when None), on telescope if given."""
		return [r for r in self.records if kind(r) == k and (mjd0 is None or r['mjd'] >= mjd0)
				and (mjd1 is None or r['mjd'] < mjd1) and (telescope is None or r.get('telescope') == telescope)]

	def last_success(self,before=None):
		"""Latest successful visit (mjd) per target key, only visits ending before mjd `before` if given."""
		out = {}
		for r in self.select('visit',mjd1=before):
			out[r['key']] = max(out.get(r['key'],-float('inf')),r['mjd'])
		return out

	def open_s(self,mjd0=None,mjd1=None,telescope=None):
		"""Successful observing time (good open-shutter seconds) per programme from blocks ending in [mjd0, mjd1)."""
		out = {}
		for r in self.select('block',mjd0,mjd1,telescope):
			out[r['programme']] = out.get(r['programme'],0.0) + r.get('open_s',0.0)
		return out

	def time_used(self,mjd0=None,mjd1=None,telescope=None):
		"""
		Bookkeeping per programme over [mjd0, mjd1): successful time (open_s), elapsed block time (elapsed_s), blocks,
		good exposures and completed visits.
		"""
		out = {}
		new = lambda: {'open_s': 0.0,'elapsed_s': 0.0,'blocks': 0,'good_exposures': 0,'visits': 0}
		for r in self.select('block',mjd0,mjd1,telescope):
			t = out.setdefault(r['programme'],new())
			t['open_s'] += r.get('open_s',0.0)
			t['elapsed_s'] += r.get('elapsed_s',0.0)
			t['blocks'] += 1
			t['good_exposures'] += r.get('n_good',0)
		for r in self.select('visit',mjd0,mjd1,telescope):
			out.setdefault(r['programme'],new())['visits'] += 1
		return out


def main():
	from .request import as_mjd
	ap = argparse.ArgumentParser(description='Successful observing time per programme from an observing record.')
	ap.add_argument('path')
	ap.add_argument('--since',help='ISO UTC or mjd (default: the start of the record)')
	ap.add_argument('--until',help='ISO UTC or mjd (default: the end of the record)')
	ap.add_argument('--telescope')
	a = ap.parse_args()
	when = lambda x: None if x is None else as_mjd(float(x)) if x.replace('.','',1).isdigit() else as_mjd(x)
	t = History(a.path).time_used(when(a.since),when(a.until),a.telescope)
	print('programme good_h elapsed_h blocks good_exposures visits')
	for p, v in sorted(t.items()):
		print(p,f"{v['open_s'] / 3600:.2f}",f"{v['elapsed_s'] / 3600:.2f}",v['blocks'],v['good_exposures'],v['visits'])


if __name__ == '__main__':
	main()
