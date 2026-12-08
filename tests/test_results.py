import json
from otehiwai_po.observatory import Telescope, night_bounds
from otehiwai_po.request import make_request
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.conditions import Conditions
from otehiwai_po.history import History
from otehiwai_po.results import write_result, read_new, obs_path, api

TEL = Telescope('moa')
M0, M1 = night_bounds(TEL,'2026-11-30')


def test_nightly_file_appended_and_read_once(tmp_path):
	root = str(tmp_path)
	p = write_result(root,'moa','look:A',1,'good',filter='R',exptime_s=60,metrics={'fwhm_arcsec': 2.1},date='2026-12-08')
	assert p == obs_path(root,'moa','2026-12-08') and p.endswith('moa/2026-12-08_moa_obs.json')
	seen = set()
	assert len(read_new(p,seen)) == 1 and read_new(p,seen) == []
	write_result(root,'moa','look:A',2,'bad',reason='cloud',date='2026-12-08')
	d = json.load(open(p))
	d['exposures'].append({'status': 'good'})   # invalid entry: skipped
	json.dump(d,open(p,'w'))
	new = read_new(p,seen)
	assert [r['exposure'] for r in new] == [2] and len(json.load(open(p))['exposures']) == 3


def test_reported_good_time_is_charged_exactly():
	h = History()
	r = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 3}],5,ra=60.0,dec=-60.0)
	d = Dispatcher(TEL,[r],M0,M1,history=h)
	dec = d.decide(M0 + 0.1,Conditions())
	d.record(dec,M0 + 0.11,3,'done',n_good=2,good_s=120.0)   # one of three exposures bad
	b = [x for x in h.records if x['kind'] == 'block'][0]
	assert b['n_good'] == 2 and b['open_s'] == 120.0
	assert not [x for x in h.records if x['kind'] == 'visit']   # the visit needs its third good exposure


def test_api_appends_valid_requests_and_refuses_bad_ones(tmp_path):
	root = str(tmp_path)
	one = {'block_id': 'look:A','exposure': 1,'status': 'good','filter': 'R','exptime_s': 60,'metrics': {'fwhm_arcsec': 2.1}}
	r = api(root,'moa',json.dumps({'exposures': [one],'night': '2026-11-30'}))
	assert r['ok'] and r['added'] == 1 and r['file'].endswith('moa/2026-11-30_moa_obs.json')
	r = api(root,'moa',json.dumps([dict(one,exposure=2,status='bad',reason='cloud'),dict(one,exposure=3)]))   # tonight
	assert r['ok'] and r['added'] == 2 and r['night'] != '2026-11-30'
	assert not api(root,'moa','{"exposures": [{"status": "good"}], "night": "2026-11-30"}')['ok']   # nothing written
	assert not api(root,'moa','not json')['ok']
	assert not api(root,'moa',json.dumps({'exposures': [one],'night': '../../etc'}))['ok']
	assert len(json.load(open(obs_path(root,'moa','2026-11-30')))['exposures']) == 1
