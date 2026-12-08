"""
One telescope per target: the request pools of several telescopes (built for each from the same programme sources)
are reduced so that each request is in one pool only, chosen on the filters the programme needs on each telescope,
the S/N it asks for and the brightness of the source (programmes.json 'allocation').
"""


def reaches(r):
	"""The request's exposures reach their target S/N in every band (predicted S/N; True where there is no model)."""
	return all(e.get('snr') is None or e['snr'] >= e['snr_target'] - 1e-6 for e in r['exposures'])


def summary(r):
	return ', '.join(f"{e['filter']} S/N {e['snr']:.1f}" if e.get('snr') is not None else f"{e['filter']} (no model)" for e in r['exposures'])


def choose(options,small='bc',large='moa'):
	"""
	Telescope for one request from its versions per telescope ({telescope: request}) and the reason. One version: that
	telescope. Otherwise the small telescope when its exposures reach the target S/N in every band (the source is
	bright enough for it, leaving the large telescope the faint ones), else the large one.
	"""
	if len(options) == 1:
		t = next(iter(options))
		return t, f'only {t} can take it'
	if small in options and reaches(options[small]):
		return small, f'bright enough for {small}: {summary(options[small])}'
	if large in options:
		why = f'{small} short of S/N ({summary(options[small])})' if small in options else f'not for {small}'
		return large, why
	t = sorted(options)[0]
	return t, 'first listed'


def allocate(pools,small='bc',large='moa'):
	"""pools: {telescope: pool}. Each request id is kept in one pool, with request['allocation'] = {telescope, reason}."""
	by = {}
	for t, p in pools.items():
		for r in p['requests']:
			by.setdefault(r['id'],{})[t] = r
	keep = {}
	for rid, opts in by.items():
		t, why = choose(opts,small,large)
		keep[rid] = t
		opts[t]['allocation'] = {'telescope': t,'reason': why,'options': sorted(opts)}
	for t, p in pools.items():
		p['requests'] = [r for r in p['requests'] if keep[r['id']] == t]
	return pools
