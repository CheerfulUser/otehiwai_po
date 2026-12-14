"""
Request pool for one telescope and night (stage 1, campus VM): gathers the requests of every programme that uses
the telescope from their sources and writes pool.json for the dispatcher. Run every few minutes; each source is
fetched no more often than its poll_s.
Run: python -m otehiwai_po.pool --telescope moa --out <dir> [--date YYYY-MM-DD] [--inbox <dir>]
"""
import argparse
import json
import os
import traceback
from datetime import datetime, timezone, timedelta
from astropy.time import Time
from .observatory import Telescope, night_bounds, load_config
from .sources import look, neo, neofixer, fink, inbox, repeats, lsst_shadow, satellites


def night_date(now,lon=None):
	"""
	The date of the night under way, as 'YYYY-MM-DD': the local date (telescopes.json site timezone) of the time
	day_start_local_h hours earlier, so a new night begins at that local clock time every day (13:00, Ryan Ridden
	2026-12-09), daylight saving included. lon is not used (kept for callers).
	"""
	from zoneinfo import ZoneInfo
	site = load_config('telescopes.json')['site']
	local = now.astimezone(ZoneInfo(site['timezone']))
	return (local - timedelta(hours=site['day_start_local_h'])).strftime('%Y-%m-%d')


def build(telescope,date,cache_dir,inbox_dir=None,now_mjd=None,programmes=None,viewer_dir=None):
	"""
	The pool: {'telescope', 'date', 'night_mjd', 'built_mjd', 'requests', 'errors'}.
	"""
	cfg = programmes or load_config('programmes.json')
	tel = telescope if isinstance(telescope,Telescope) else Telescope(telescope)
	m0, m1 = night_bounds(tel,date)
	now_mjd = now_mjd or Time.now().mjd
	vdir = viewer_dir or os.environ.get('MJO_VIEWER')
	progs = {k: v for k, v in cfg['programmes'].items() if tel.name in v.get('telescopes',[]) and v.get('scheduled',True)}
	reqs, errors = [], {}
	steps = {'look': lambda c: look.requests(tel,c,cache_dir,night_mjd0=m0,night_mjd1=m1),
			 'neo': lambda c: neo.requests(tel,c,cache_dir,m0,m1,now_mjd),
			 'neofixer': lambda c: neofixer.requests(tel,c,cache_dir,m0,m1,now_mjd),
			 'fink': lambda c: (fink.poll(c,cache_dir,now_mjd), fink.requests(tel,c,cache_dir,m0,m1))[1],
			 'inbox': lambda c: inbox.requests(inbox_dir,now_mjd,telescope=tel,viewer_dir=vdir,night_mjd0=m0,night_mjd1=m1),
			 'lsst_shadow': lambda c: lsst_shadow.requests(tel,c),
			 'satellite': lambda c: satellites.requests(tel,c,vdir,m0,m1,now_mjd)}
	for name, c in progs.items():
		try:
			rs = steps[name](c)
			for r in rs:
				r.setdefault('telescopes',c['telescopes'])
			reqs += rs
		except Exception as e:
			errors[name] = f'{type(e).__name__}: {e}'
			traceback.print_exc()
	if cfg.get('repeats'):
		rs = repeats.requests(tel,cfg['repeats'],[r for r in reqs if r['programme'] != 'lsst_shadow'])
		for r in rs:
			r.setdefault('telescopes',[tel.name])
		reqs += rs
	return {'telescope': tel.name,'date': date,'night_mjd': [m0,m1],'built_mjd': now_mjd,'requests': reqs,'errors': errors}


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--telescope',default='moa',help='one telescope, or several (moa,bc) built together and allocated (otehiwai_po.allocate)')
	ap.add_argument('--out',required=True)
	ap.add_argument('--date')
	ap.add_argument('--inbox')
	ap.add_argument('--viewer',help='site monitor directory (for live satellite catalogue in satellite/inbox targets)')
	a = ap.parse_args()
	pools = {}
	for name in a.telescope.split(','):
		tel = Telescope(name)
		date = a.date or night_date(datetime.now(timezone.utc))   # a new night from 13:00 local
		pools[name] = build(tel,date,os.path.join(a.out,'cache'),a.inbox,viewer_dir=a.viewer)
	if len(pools) > 1:
		from .allocate import allocate
		alloc = load_config('programmes.json').get('allocation',{})
		allocate(pools,small=alloc.get('small','bc'),large=alloc.get('large','moa'),handover=alloc.get('cloud_handover'))
	os.makedirs(a.out,exist_ok=True)
	for name, p in pools.items():
		path = os.path.join(a.out,f'pool_{name}.json')
		json.dump(p,open(path + '.tmp','w'))
		os.replace(path + '.tmp',path)
		by = {}
		for r in p['requests']:
			by[r['programme']] = by.get(r['programme'],0) + 1
		print(f"{path}: {len(p['requests'])} requests {by}; errors {p['errors']}",flush=True)


if __name__ == '__main__':
	main()
