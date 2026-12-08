"""
Client for the dynamic scheduler's exposure-result API, for the observing computer. Standard library only: copy this one
file onto the observing computer. It sends one exposure result (or several) as JSON over SSH to whetu, where a key that
may only run the submit command for this telescope appends it to tonight's results file
(/home/phys/astronomy/rri38/observation/<telescope>/<date>_<telescope>_obs.json). The telescope is fixed by the key.

	python results_client.py --host rri38@whetu.phys.canterbury.ac.nz --key ~/.ssh/mjo_obs_moa \\
	    --block 'look:29P' --exposure 1 --status good --filter R --exptime 60 --file MOA_0001.fits --metric fwhm_arcsec=2.1

or from Python: submit({'block_id': 'look:29P', 'exposure': 1, 'status': 'good', ...}, host, key). Prints the reply,
{"ok": true, "file": ..., "added": 1, "night": ...}; exit status 0 on success.
block_id is the block's id in the schedule file; exposure counts from 1 within the block; status is good, bad or
aborted (the block was stopped).
"""
import argparse
import json
import subprocess
import sys
from datetime import datetime, timezone


def submit(entries,host,key=None,night=None,timeout=30):
	"""Send one exposure (dict) or several (list); returns the reply dict."""
	body = {'exposures': entries if isinstance(entries,list) else [entries]}
	if night:
		body['night'] = night
	cmd = ['ssh','-T','-o','BatchMode=yes','-o',f'ConnectTimeout={timeout}'] + (['-i',key] if key else []) + [host]
	r = subprocess.run(cmd,input=json.dumps(body).encode(),capture_output=True,timeout=timeout + 30)
	try:
		return json.loads(r.stdout.decode().strip().splitlines()[-1])
	except (IndexError,ValueError):
		return {'ok': False,'error': f'no reply (ssh exit {r.returncode}): {r.stderr.decode(errors="replace").strip()}'}


def main():
	ap = argparse.ArgumentParser(description='Send an exposure result to the dynamic scheduler.')
	ap.add_argument('--host',required=True,help='user@host of the results API')
	ap.add_argument('--key',help='private key for the API (the observing computer\\'s key for its telescope)')
	ap.add_argument('--night',help='night (local date of its start); default the night under way on the server')
	ap.add_argument('--block',required=True)
	ap.add_argument('--exposure',type=int,required=True)
	ap.add_argument('--status',required=True,choices=('good','bad','aborted'))
	ap.add_argument('--reason')
	ap.add_argument('--filter')
	ap.add_argument('--exptime',type=float)
	ap.add_argument('--start')
	ap.add_argument('--end',default=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'))
	ap.add_argument('--file')
	ap.add_argument('--metric',action='append',default=[],help='name=value, repeatable')
	a = ap.parse_args()
	e = {'block_id': a.block,'exposure': a.exposure,'status': a.status,'reason': a.reason,'filter': a.filter,'exptime_s': a.exptime,
		 'start_utc': a.start,'end_utc': a.end,'file': a.file,'metrics': {k: float(v) for k, v in (m.split('=',1) for m in a.metric)}}
	reply = submit(e,a.host,a.key,a.night)
	print(json.dumps(reply))
	sys.exit(0 if reply.get('ok') else 1)


if __name__ == '__main__':
	main()
