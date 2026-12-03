"""
Requests for replaying MOA nights from cached source data (no network): the LOOK list pulled on 2026-11-24
(mjo_feeds scheduler/targets_2026-11-24.json, one row per comet) and the Fink alerts pulled the same day
(fink_2026-11-24.json). Imported by speed_check.py and replay_moa.py.
"""
import json
from pathlib import Path
from otehiwai_po.observatory import Telescope, night_bounds, load_config
from otehiwai_po.sources import look, fink, repeats, lsst_shadow

import os
FEEDS = Path(os.environ.get('MJO_FEEDS','/Users/rridden/Documents/work/code/mt_john/mjo_feeds')) / 'scheduler'


def look_table(path=None):
	rows = {}
	for e in json.load(open(path or FEEDS / 'targets_2026-11-24.json')):
		if e['source'] == 'LOOK' and e['object'] not in rows:
			rows[e['object']] = {'Target Name': e['object'].replace('_22S01',''),'R.A.': e['ra'],'Dec.': e['dec'],
								 'V Mag.': e['magnitude'],'Rate ("/min)': e['rate'],'priority': e['priority']}
	return list(rows.values())


def night_requests(date,tel=None,cfg=None,look_path=None,fink_path=None):
	tel = tel or Telescope('moa')
	cfg = cfg or load_config('programmes.json')
	m0, m1 = night_bounds(tel,date)
	reqs = look.requests(tel,cfg['programmes']['look'],None,table=look_table(look_path))
	alerts = json.load(open(fink_path or FEEDS / 'fink_2026-11-24.json'))['alerts']
	reqs += fink.requests(tel,cfg['programmes']['fink'],None,m0,m1,alerts=alerts)
	reqs += lsst_shadow.requests(tel,cfg['programmes']['lsst_shadow'])
	reqs += repeats.requests(tel,cfg['repeats'],[r for r in reqs if r['programme'] != 'lsst_shadow'])
	for r in reqs:
		r['telescopes'] = ['moa']
	return tel, cfg, m0, m1, reqs
