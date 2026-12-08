"""
Exposure results: the hook through which a telescope reports each exposure back to the dispatcher.

The telescope (or its control software) writes one JSON file per finished exposure into the dispatcher's results
folder for that telescope (run.py --results; on whetu /home/phys/astronomy/rri38/scheduler/live/results/<telescope>/).
Write it whole and then rename it into place (as write_result does) so a half-written file is never read. Fields:
	telescope   'moa' | 'bc' (required)
	block_id    the request id of the block, as the dispatch file gives it (block.id) (required)
	exposure    1-based number of the exposure within the block (required)
	status      'good' (usable), 'bad' (taken but not usable: cloud, tracking, focus ...) or 'aborted' (the block was
	            stopped at this exposure) (required)
	reason      why an exposure is bad or the block aborted (free text)
	filter, exptime_s, start_utc, end_utc (ISO UTC), file (frame name or path)
	metrics     optional numbers, e.g. {'fwhm_arcsec': 2.1, 'sky_adu': 1450, 'snr': 11.2, 'zeropoint': 24.0}
The dispatcher reads new files every step and moves them into done/ beside them. Good exposures count toward the visit
and the programme's time; the block ends when all its exposures are reported or one reports 'aborted'.
Write one from Python: write_result(folder, telescope, block_id, exposure, status, ...), or from a shell:
	python -m otehiwai_po.results --dir <folder> --telescope moa --block 'look:29P' --exposure 1 --status good --filter R \
	    --exptime 60 --file MOA_0001.fits --metric fwhm_arcsec=2.1
"""
import argparse
import json
import os
import time
from datetime import datetime, timezone

REQUIRED = ('telescope','block_id','exposure','status')
STATUSES = ('good','bad','aborted')


def utc_now():
	return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def write_result(folder,telescope,block_id,exposure,status,reason=None,filter=None,exptime_s=None,start_utc=None,end_utc=None,
				 file=None,metrics=None):
	"""Write one exposure result into folder (atomically). Returns its path."""
	if status not in STATUSES:
		raise ValueError(f'status must be one of {STATUSES}')
	os.makedirs(folder,exist_ok=True)
	rec = {'telescope': telescope,'block_id': block_id,'exposure': int(exposure),'status': status,'reason': reason,
		   'filter': filter,'exptime_s': exptime_s,'start_utc': start_utc,'end_utc': end_utc or utc_now(),'file': file,
		   'metrics': metrics or {},'written_utc': utc_now()}
	name = f"{time.strftime('%Y%m%dT%H%M%S',time.gmtime())}_{int(time.time() * 1e6) % 1000000:06d}_{telescope}_{int(exposure):03d}.json"
	tmp = os.path.join(folder,'.' + name + '.tmp')
	with open(tmp,'w') as f:
		json.dump(rec,f)
	os.replace(tmp,os.path.join(folder,name))
	return os.path.join(folder,name)


def read_new(folder):
	"""
	New results in folder, oldest first, each moved into folder/done/ once read. Files that are not valid results go to
	folder/rejected/ with the reason printed.
	"""
	if not folder or not os.path.isdir(folder):
		return []
	out = []
	for name in sorted(n for n in os.listdir(folder) if n.endswith('.json') and not n.startswith('.')):
		p = os.path.join(folder,name)
		try:
			r = json.load(open(p))
			miss = [k for k in REQUIRED if r.get(k) in (None,'')]
			if miss or r['status'] not in STATUSES:
				raise ValueError(f'missing {miss}' if miss else f"status {r['status']!r}")
			r['exposure'] = int(r['exposure'])
			r['source_file'] = name
			out.append(r)
			dest = 'done'
		except (OSError,ValueError,TypeError) as e:
			print(f'exposure result {name} rejected: {e}',flush=True)
			dest = 'rejected'
		os.makedirs(os.path.join(folder,dest),exist_ok=True)
		os.replace(p,os.path.join(folder,dest,name))
	return out


def main():
	ap = argparse.ArgumentParser(description='Report one exposure result to the dynamic scheduler.')
	ap.add_argument('--dir',required=True)
	ap.add_argument('--telescope',required=True)
	ap.add_argument('--block',required=True,help='block id (request id) from the dispatch file')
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
	print(write_result(a.dir,a.telescope,a.block,a.exposure,a.status,a.reason,a.filter,a.exptime,a.start,a.end,a.file,metrics))


if __name__ == '__main__':
	main()
