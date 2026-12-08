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
from .sources import look, neo, fink, inbox, repeats, lsst_shadow


def night_date(now,lon):
	"""
	Local date of the night under way (local time minus 12 h), as 'YYYY-MM-DD'.
	"""
	return (now + timedelta(hours=lon / 15.0 - 12)).strftime('%Y-%m-%d')


def build_from(telescope,date,lead_h):
	"""When the night of date starts to be scheduled (MJD): lead_h hours before its sunset (the Sun at the horizon)."""
	sunset = night_bounds(telescope,date,sun_alt=0.0)[0]
	return None if sunset is None else sunset - lead_h / 24.0


def build(telescope,date,cache_dir,inbox_dir=None,now_mjd=None,programmes=None):
	"""
	The pool: {'telescope', 'date', 'night_mjd', 'built_mjd', 'requests', 'errors'}.
	"""
	cfg = programmes or load_config('programmes.json')
	tel = telescope if isinstance(telescope,Telescope) else Telescope(telescope)
	m0, m1 = night_bounds(tel,date)
	now_mjd = now_mjd or Time.now().mjd
	progs = {k: v for k, v in cfg['programmes'].items() if tel.name in v.get('telescopes',[]) and v.get('scheduled',True)}
	reqs, errors = [], {}
	steps = {'look': lambda c: look.requests(tel,c,cache_dir),
			 'neo': lambda c: neo.requests(tel,c,cache_dir,m0,m1,now_mjd),
			 'fink': lambda c: (fink.poll(c,cache_dir,now_mjd), fink.requests(tel,c,cache_dir,m0,m1))[1],
			 'inbox': lambda c: inbox.requests(inbox_dir,now_mjd),
			 'lsst_shadow': lambda c: lsst_shadow.requests(tel,c)}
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
	a = ap.parse_args()
	pools = {}
	lead_h = load_config('programmes.json')['dispatch'].get('build_lead_h')
	for name in a.telescope.split(','):
		tel = Telescope(name)
		date = a.date or night_date(datetime.now(timezone.utc),tel.lon)
		start = build_from(tel,date,lead_h) if lead_h is not None and not a.date else None
		if start is not None and Time.now().mjd < start:   # tonight's schedule is not built yet: the last one stays
			print(f"{name}: the night of {date} is scheduled from {Time(start,format='mjd').isot[:16]} UTC ({lead_h:g} h before sunset)",flush=True)
			continue
		pools[name] = build(tel,date,os.path.join(a.out,'cache'),a.inbox)
	if not pools:
		return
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
