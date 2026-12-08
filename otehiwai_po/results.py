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
Writing (all append under a lock, so several writers never clash):
	API for an observing computer: JSON on stdin to `python -m otehiwai_po.results api --root <root> --telescope <tel>`,
	    run as an SSH forced command on whetu (mjo_feeds observation_api.sh) for a key that may do nothing else; the
	    body is one exposure, a list of them, or {"exposures": [...], "night": "YYYY-MM-DD"}; the reply is one JSON line
	    {"ok": true, "file": ..., "added": n, "night": ...} or {"ok": false, "error": ...}. The client is
	    otehiwai_po/results_client.py (standard library only, to copy onto the observing computer).
	Python on whetu: write_result(root, telescope, block_id, exposure, status, ...).
	Shell on whetu: python -m otehiwai_po.results add --root <root> --telescope moa --block 'look:29P' --exposure 1 \
	    --status good --filter R --exptime 60 --file MOA_0001.fits --metric fwhm_arcsec=2.1
"""
import argparse
import fcntl
import json
import os
import sys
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


FIELDS = ('block_id','exposure','status','reason','filter','exptime_s','start_utc','end_utc','file','metrics')


def clean(r):
	"""A validated exposure entry (only the documented fields), or ValueError."""
	if not isinstance(r,dict):
		raise ValueError('an exposure must be a JSON object')
	miss = [f for f in REQUIRED if r.get(f) in (None,'')]
	if miss:
		raise ValueError(f'missing {miss}')
	if r['status'] not in STATUSES:
		raise ValueError(f"status {r['status']!r} is not one of {STATUSES}")
	out = {f: r.get(f) for f in FIELDS}
	out['exposure'] = int(r['exposure'])
	out['metrics'] = {k: v for k, v in (r.get('metrics') or {}).items() if isinstance(v,(int,float,str))}
	out['end_utc'] = out['end_utc'] or utc_now()
	out['written_utc'] = utc_now()
	return out


def append(root,telescope,entries,date=None):
	"""Append validated entries to the night's file under a lock (rewritten whole, atomically). Returns the path."""
	rows = [clean(r) for r in entries]
	date = date or tonight(telescope)
	path = obs_path(root,telescope,date)
	os.makedirs(os.path.dirname(path),exist_ok=True)
	with open(path + '.lock','w') as lk:
		fcntl.flock(lk,fcntl.LOCK_EX)
		tmp = path + '.tmp'
		json.dump({'telescope': telescope,'night': date,'exposures': load(path) + rows},open(tmp,'w'),indent=1)
		os.chmod(tmp,0o644)
		os.replace(tmp,path)
	return path


def write_result(root,telescope,block_id,exposure,status,reason=None,filter=None,exptime_s=None,start_utc=None,end_utc=None,
				 file=None,metrics=None,date=None):
	"""Append one exposure result to the night's file. Returns the file's path."""
	return append(root,telescope,[{'block_id': block_id,'exposure': exposure,'status': status,'reason': reason,'filter': filter,
								  'exptime_s': exptime_s,'start_utc': start_utc,'end_utc': end_utc,'file': file,'metrics': metrics}],date)


def api(root,telescope,body):
	"""The API's work for one request body (JSON text): a reply dict."""
	try:
		d = json.loads(body)
		night = None
		if isinstance(d,dict) and 'exposures' in d:
			night, rows = d.get('night'), d['exposures']
		else:
			rows = d if isinstance(d,list) else [d]
		if night is not None:
			datetime.strptime(night,'%Y-%m-%d')
		if not rows:
			raise ValueError('no exposures')
		path = append(root,telescope,rows,night)
		return {'ok': True,'file': path,'added': len(rows),'night': night or tonight(telescope)}
	except (ValueError,TypeError,KeyError) as e:
		return {'ok': False,'error': str(e)}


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
	ap = argparse.ArgumentParser(description='Exposure results for the dynamic scheduler.')
	sub = ap.add_subparsers(dest='cmd',required=True)
	p = sub.add_parser('api',help='read one request (JSON) from stdin and append it; reply with one JSON line')
	p.add_argument('--root',required=True,help='results root (on whetu /home/phys/astronomy/rri38/observation)')
	p.add_argument('--telescope',required=True,help='fixed by the forced command: a key writes for its telescope only')
	p = sub.add_parser('add',help='append one result given on the command line')
	p.add_argument('--root',required=True)
	p.add_argument('--telescope',required=True)
	p.add_argument('--date',help='night (local date of its start); default tonight')
	p.add_argument('--block',required=True,help='block id (request id) from the schedule file')
	p.add_argument('--exposure',type=int,required=True,help='1-based number within the block')
	p.add_argument('--status',required=True,choices=STATUSES)
	p.add_argument('--reason')
	p.add_argument('--filter')
	p.add_argument('--exptime',type=float)
	p.add_argument('--start')
	p.add_argument('--end')
	p.add_argument('--file')
	p.add_argument('--metric',action='append',default=[],help='name=value, repeatable')
	a = ap.parse_args()
	if a.cmd == 'api':
		reply = api(a.root,a.telescope,sys.stdin.read(1 << 20))
		print(json.dumps(reply),flush=True)
		sys.exit(0 if reply['ok'] else 1)
	metrics = {k: float(v) for k, v in (m.split('=',1) for m in a.metric)}
	print(write_result(a.root,a.telescope,a.block,a.exposure,a.status,a.reason,a.filter,a.exptime,a.start,a.end,a.file,metrics,a.date))


if __name__ == '__main__':
	main()
