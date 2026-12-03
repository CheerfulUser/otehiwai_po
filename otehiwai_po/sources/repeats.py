"""
Repeats of the programmes' fixed-position targets at lower priority, so the scheduler can cover all available time with
the programmes' own targets: one visit in each other filter, and revisits in the first filter at a cadence. Repeats keep
their programme (programmes.json 'repeats').
"""
from ..request import make_request


def requests(telescope,cfg,others):
	out = []
	seen = set()
	for r in others:
		if 'track' in r or r.get('meta',{}).get('repeat') or r['id'] in seen:
			continue
		seen.add(r['id'])
		used = {e['filter'] for e in r['exposures']}
		e0 = r['exposures'][0]
		common = dict(ra=r['ra'],dec=r['dec'],magnitude=r.get('magnitude'),created=r.get('created'),source=r.get('source'))
		for f in cfg['other_filters']:
			if f in used or f not in telescope.filters:
				continue
			out.append(make_request(r['programme'],f"{r['name']} ({f})",[{'filter': f,'exptime': e0['exptime'],'count': e0['count']}],
									cfg['other_filter_priority'],meta={'repeat': 'filter'},**common))
		out.append(make_request(r['programme'],f"{r['name']} (revisit)",[dict(e0)],cfg['revisit_priority'],visits=cfg['revisit_visits'],
								cadence_s=cfg['revisit_cadence_s'],meta={'repeat': 'revisit'},**common))
	return out
