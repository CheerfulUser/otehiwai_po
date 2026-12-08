"""
Successful visits across nights, for programme weighting and cadence.

One JSON line per completed visit (a visit counts when all its exposures are good, as the Dispatcher counts
completion): mjd (end), programme, key (programme and target name, stable from night to night), id, name,
open_s (good open-shutter seconds), n_good. The Dispatcher reads it at the start of a night and appends to it
as visits complete.
"""
import json
import os


def target_key(r):
	return f"{r['programme']}:{r['name']}"


class History():
	def __init__(self,path=None,records=None):
		"""
		Visits from path (JSON lines; created on the first add) and/or records; path None keeps them in memory.
		"""
		self.path = path
		self.records = list(records or [])
		if path and os.path.exists(path):
			with open(path) as f:
				self.records += [json.loads(l) for l in f if l.strip()]

	def add(self,rec):
		self.records.append(rec)
		if self.path:
			with open(self.path,'a') as f:
				f.write(json.dumps(rec) + '\n')

	def last_success(self,before=None):
		"""Latest successful visit (mjd) per target key, only visits ending before mjd `before` if given."""
		out = {}
		for r in self.records:
			if before is None or r['mjd'] < before:
				out[r['key']] = max(out.get(r['key'],-float('inf')),r['mjd'])
		return out

	def open_s(self,mjd0,mjd1):
		"""Good open-shutter seconds per programme from visits ending in [mjd0, mjd1)."""
		out = {}
		for r in self.records:
			if mjd0 <= r['mjd'] < mjd1:
				out[r['programme']] = out.get(r['programme'],0.0) + r.get('open_s',0.0)
		return out
