from otehiwai_po.observatory import Telescope
from otehiwai_po.sources.neo import fits_detector, unc_at


def test_three_sigma_region_must_fit_the_detector_with_margin():
	moa, bc = Telescope('moa'), Telescope('bc')
	# RdSH527 tonight: 1 sigma 6.2' now -> 3 sigma 18.6': too big for the B&C (11.3'), fine for MOA (41.3')
	assert not fits_detector(bc,18.6) and fits_detector(moa,18.6)
	assert fits_detector(bc,11.0) and not fits_detector(bc,11.5)
	assert not fits_detector(moa,3 * 2100)   # a lost object fits neither
	u = {'unc': 6.2,'unc_p1': 39.0,'mjd': 61382.0}
	assert unc_at(u,61382.25) == 6.2 + (39.0 - 6.2) * 0.25 and unc_at(u,61381.0) == 6.2


def test_object_moves_from_bc_to_moa_as_its_uncertainty_grows(monkeypatch):
	from otehiwai_po.sources import neo
	moa, bc = Telescope('moa'), Telescope('bc')
	cfg = {'max_mag': 21.0,'filter': 'R','telescope_filters': {'moa': ['R'],'bc': ['g','r','i']},'snr': 3,'block_s': 900,'priority': 0,
		   'too': True,'poll_s': 600,'uncertainty': 'scout','unknown_unc_telescopes': ['moa'],'unc_lookahead_s': 300}
	row = {'Temp Desig': 'X1','R.A.': '05 04.9','Decl.': '-17 55','V': 18.0,'Score': 100,'Not Seen/dys': 0.1,'NObs': 5,'Arc': 0.1,
		   'H': 20,'Discovery': '2026 12 08.1','Updated': 'Dec. 8.40 UT'}
	m0, m1 = 61382.39, 61382.65
	monkeypatch.setattr(neo,'cached',lambda d, n, p, f: {'X1': {'unc': 1.0,'unc_p1': 49.0,'mjd': m0}})   # 3 sigma grows from 3' by 2' an hour
	names = lambda tel, now: [r['name'] for r in neo.requests(tel,cfg,'',m0,m1,now_mjd=now,rows=[row])]
	assert names(bc,m0) == ['X1'] and names(moa,m0) == ['X1']   # early: fits both
	late = m0 + 0.2                                             # ~4.8 h on: 3 sigma ~ 18' + lookahead > 11.3'
	assert names(bc,late) == [] and names(moa,late) == ['X1']
