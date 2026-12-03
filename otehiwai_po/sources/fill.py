"""
Filler requests at the lowest priorities, so the dispatcher always has something to observe while any of the sky is
clear: repeats of the night's fixed-position targets in the telescope's other filters (one visit each), and the LSST
Deep Drilling Fields revisited every cadence_s while observable (the draft MOA shadow survey).
"""
from ..request import make_request


def requests(telescope,cfg,others):
	out = []
	seen = set()
	for r in others:
		if 'track' in r or r['programme'] == 'fill' or r['name'] in seen:
			continue
		seen.add(r['name'])
		used = {e['filter'] for e in r['exposures']}
		e0 = r['exposures'][0]
		for f in cfg['repeat_filters']:
			if f in used or f not in telescope.filters:
				continue
			out.append(make_request('fill',f"{r['name']} {f}",[{'filter': f,'exptime': e0['exptime'],'count': e0['count']}],cfg['repeat_priority'],
									ra=r['ra'],dec=r['dec'],magnitude=r.get('magnitude'),created=r.get('created'),source=f"repeat of {r['programme']}"))
	for name, ra, dec in cfg['ddf']:
		out.append(make_request('fill',name,[{'filter': cfg['filter'],'exptime': cfg['exptime_s'],'count': cfg['count']}],cfg['priority'],
								ra=ra,dec=dec,visits=cfg['visits'],cadence_s=cfg['cadence_s'],source='LSST DDF'))
	return out
