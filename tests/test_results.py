import json
from otehiwai_po.observatory import Telescope, night_bounds
from otehiwai_po.request import make_request
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.conditions import Conditions
from otehiwai_po.history import History
from otehiwai_po.results import write_result, read_new

TEL = Telescope('moa')
M0, M1 = night_bounds(TEL,'2026-11-30')


def test_results_are_read_once_and_bad_files_rejected(tmp_path):
	d = str(tmp_path)
	write_result(d,'moa','look:A',1,'good',filter='R',exptime_s=60,metrics={'fwhm_arcsec': 2.1})
	(tmp_path / 'junk.json').write_text(json.dumps({'status': 'good'}))
	rs = read_new(d)
	assert len(rs) == 1 and rs[0]['metrics']['fwhm_arcsec'] == 2.1
	assert read_new(d) == []
	assert (tmp_path / 'rejected' / 'junk.json').exists()


def test_reported_good_time_is_charged_exactly():
	h = History()
	r = make_request('look','A',[{'filter': 'R','exptime': 60,'count': 3}],5,ra=60.0,dec=-60.0)
	d = Dispatcher(TEL,[r],M0,M1,history=h)
	dec = d.decide(M0 + 0.1,Conditions())
	d.record(dec,M0 + 0.11,3,'done',n_good=2,good_s=120.0)   # one of three exposures bad
	b = [x for x in h.records if x['kind'] == 'block'][0]
	assert b['n_good'] == 2 and b['open_s'] == 120.0
	assert not [x for x in h.records if x['kind'] == 'visit']   # the visit needs its third good exposure
