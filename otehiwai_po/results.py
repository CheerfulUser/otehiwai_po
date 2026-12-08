"""
Exposure results: the hook through which a telescope reports each exposure back to the dispatcher.

One file per telescope per night, <root>/<telescope>/<date>_<telescope>_obs.json (on whetu
/home/phys/astronomy/rri38/observation/), date the local date of the start of the night (pool.night_date). The telescope
(or its control software) rewrites the whole file with each new exposure appended, writing a temporary file and renaming
it into place so the dispatcher never reads half a file:
	{"telescope": "moa", "night": "2026-12-08", "exposures": [{...}, {...}]}
Each exposure:
	block_id    the request id of the block, as the schedule file gives it (block.id) (required)
	exposure    1-based number of the exposure within the block (required)
	status      'good' (usable), 'bad' (taken but not usable: cloud, tracking, focus ...) or 'aborted' (the block was
	            stopped at this exposure) (required)
	reason      why an exposure is bad or the block aborted (free text)
	filter, exptime_s, start_utc, end_utc (ISO UTC), file (frame name or path)
	metrics     optional numbers, e.g. {"fwhm_arcsec": 2.1, "sky_adu": 1450, "snr": 11.2, "zeropoint": 24.0}
The dispatcher reads the file every step and takes the exposures it has not seen (it never changes the file). Good
exposures count toward the visit and the programme's time; a block ends when all its exposures are reported or one
reports 'aborted'.
Append one from Python: write_result(root, telescope, block_id, exposure, status, ...), or from a shell:
	python -m otehiwai_po.results --root <root> --telescope moa --block 'look:29P' --exposure 1 --status good --filter R \
	    --exptime 60 --file MOA_0001.fits --metric fwhm_arcsec=2.1
"""
import argparse
import json
import os
from datetime import datetime, timezone

REQUIRED = ('block_id','exposure','status')
STATUSES = ('good','bad','aborted')


def utc_now():
	return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def tonight(telescope):
	"""Local date of the start of the night under way for a telescope (pool.night_date)."""
	from .observatory import Telescope
	from .pool import night_date
	return night_date(datetime.now(timezone.utc),Telescope(telescope).lon)


def obs_path(root,telescope,date):
	return os.path.join(root,telescope,f'{date}_{telescope}_obs.json')


def load(path):
	"""The exposures in a night's results file ([] if there is none); a bare list is accepted too."""
	if not path or not os.path.exists(path):
		return []
	d = json.load(open(path))
	return d.get('exposures',[]) if isinstance(d,dict) else list(d)


def key(r):
	return f"{r.get('block_id')}|{r.get('exposure')}|{r.get('end_utc') or r.get('written_utc')}"


def write_result(root,telescope,block_id,exposure,status,reason=None,filter=None,exptime_s=None,start_utc=None,end_utc=None,
				 file=None,metrics=None,date=None):
	"""Append one exposure result to the night's file (rewritten whole, atomically). Returns the file's path."""
	if status not in STATUSES:
		raise ValueError(f'status must be one of {STATUSES}')
	date = date or tonight(telescope)
	path = obs_path(root,telescope,date)
	os.makedirs(os.path.dirname(path),exist_ok=True)
	rec = {'block_id': block_id,'exposure': int(exposure),'status': status,'reason': reason,'filter': filter,
		   'exptime_s': exptime_s,'start_utc': start_utc,'end_utc': end_utc or utc_now(),'file': file,'metrics': metrics or {},
		   'written_utc': utc_now()}
	tmp = path + '.tmp'
	json.dump({'telescope': telescope,'night': date,'exposures': load(path) + [rec]},open(tmp,'w'),indent=1)
	os.replace(tmp,path)
	return path


def read_new(path,seen):
	"""
	Exposures in the night's file not in seen (a set of keys, updated here), in file order. Entries that are not valid
	results are reported once and skipped.
	"""
	try:
		rows = load(path)
	except (OSError,ValueError) as e:   # mid-write or malformed: try again next step
		print(f'results file {path} not read: {e}',flush=True)
		return []
	out = []
	for i, r in enumerate(rows):
		k = key(r) if isinstance(r,dict) else f'invalid:{i}'
		if k in seen:
			continue
		seen.add(k)
		miss = [f for f in REQUIRED if not isinstance(r,dict) or r.get(f) in (None,'')]
		if miss or r['status'] not in STATUSES:
			print(f"results file {path}: entry {i} skipped ({'missing ' + str(miss) if miss else 'status ' + repr(r['status'])})",flush=True)
			continue
		r = dict(r,exposure=int(r['exposure']))
		out.append(r)
	return out


def main():
	ap = argparse.ArgumentParser(description='Report one exposure result to the dynamic scheduler.')
	ap.add_argument('--root',required=True,help='results root (on whetu /home/phys/astronomy/rri38/observation)')
	ap.add_argument('--telescope',required=True)
	ap.add_argument('--date',help='night (local date of its start); default tonight')
	ap.add_argument('--block',required=True,help='block id (request id) from the schedule file')
	ap.add_argument('--exposure',type=int,required=True,help='1-based number within the block')
	ap.add_argument('--status',required=True,choices=STATUSES)
	ap.add_argument('--reason')
	ap.add_argument('--filter')
	ap.add_argument('--exptime',type=float)
	ap.add_argument('--start')
	ap.add_argument('--end')
	ap.add_argument('--file')
	ap.add_argument('--metric',action='append',default=[],help='name=value, repeatable')
	a = ap.parse_args()
	metrics = {k: float(v) for k, v in (m.split('=',1) for m in a.metric)}
	print(write_result(a.root,a.telescope,a.block,a.exposure,a.status,a.reason,a.filter,a.exptime,a.start,a.end,a.file,metrics,a.date))


if __name__ == '__main__':
	main()
