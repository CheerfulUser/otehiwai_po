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
