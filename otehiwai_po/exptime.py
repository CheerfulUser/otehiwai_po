"""
Exposure times from the measured detector model (telescopes.json 'detector' and 'bands').

For a point source of AB magnitude m in band b at airmass X, exposure t s: signal S = t 10^(-0.4 (m - zp0 + k (X - 1)))
ADU with zp0 the zero point for 1 ADU/s at airmass 1 and k the extinction; variance S / gain + n_eff (sky t / gain +
rn^2) ADU^2 with n_eff = kappa (FWHM / pixel)^2 pixels the noise-equivalent area of the PSF extraction, sky the sky
rate in ADU/s/pixel from the surface brightness mu (mag/arcsec^2), sky = 10^(-0.4 (mu - zp0)) pixel^2, and rn the
read noise in ADU. S/N = S / sqrt(variance). The band parameters are the measured medians (Octans: mjo_notes
instruments/octans/2026-12-06_octans_detection_limits.md); sky, FWHM and airmass can be given per call.
"""
import numpy as np


def _band(det,band,sky_mag,fwhm_arcsec,airmass):
	b = det['bands'][band]
	zp = b['zp0_1adu_s'] - (b['k_mag_per_airmass'] or 0.0) * (airmass - 1.0)
	mu = b['sky_mag_arcsec2'] if sky_mag is None else sky_mag
	fw = b['fwhm_arcsec'] if fwhm_arcsec is None else fwhm_arcsec
	sky = 10**(-0.4 * (mu - b['zp0_1adu_s'])) * det['pixel_scale_arcsec']**2
	n_eff = b['kappa'] * (fw / det['pixel_scale_arcsec'])**2
	rn = det['read_noise_e'] / det['gain_e_per_adu']
	return zp, sky, n_eff, rn, det['gain_e_per_adu']


def snr(mag,exptime,band,det,sky_mag=None,fwhm_arcsec=None,airmass=1.2):
	"""
	Signal to noise of a point source of AB magnitude mag in exptime s. Broadcasts over mag and exptime.
	"""
	zp, sky, n_eff, rn, g = _band(det,band,sky_mag,fwhm_arcsec,airmass)
	t = np.asarray(exptime,dtype=float)
	S = t * 10**(-0.4 * (np.asarray(mag,dtype=float) - zp))
	return S / np.sqrt(S / g + n_eff * (sky * t / g + rn**2))


def exptime(mag,snr_target,band,det,sky_mag=None,fwhm_arcsec=None,airmass=1.2):
	"""
	Exposure (s) giving snr_target on a point source of AB magnitude mag: the positive root of
	F^2 t^2 - n^2 (F + n_eff sky) t / gain - n^2 n_eff rn^2 = 0 with F the source rate in ADU/s.
	"""
	zp, sky, n_eff, rn, g = _band(det,band,sky_mag,fwhm_arcsec,airmass)
	F = 10**(-0.4 * (np.asarray(mag,dtype=float) - zp))
	n2 = float(snr_target)**2
	B = n2 * (F + n_eff * sky) / g
	C = n2 * n_eff * rn**2
	return (B + np.sqrt(B**2 + 4 * F**2 * C)) / (2 * F**2)


def limiting_magnitude(snr_target,exptime_s,band,det,sky_mag=None,fwhm_arcsec=None,airmass=1.2):
	"""
	AB magnitude reaching snr_target in exptime_s: S = (n^2 / gain + sqrt(n^4 / gain^2 + 4 n^2 V)) / 2 with
	V = n_eff (sky t / gain + rn^2).
	"""
	zp, sky, n_eff, rn, g = _band(det,band,sky_mag,fwhm_arcsec,airmass)
	t = np.asarray(exptime_s,dtype=float)
	n2 = float(snr_target)**2
	V = n_eff * (sky * t / g + rn**2)
	S = (n2 / g + np.sqrt(n2**2 / g**2 + 4 * n2 * V)) / 2
	return zp - 2.5 * np.log10(S / t)


def standard(want,ladder,hi=None):
	"""
	An exposure time on the telescope's standard ladder (telescopes.json standard_exptimes_s), so the darks needed stay
	few: the shortest standard time at or above want, or where that would pass hi (the longest exposure or the trailing
	limit) the longest standard time at or below hi. Without a ladder (or none at or below hi), want rounded up to whole
	seconds.
	"""
	if ladder:
		ok = sorted(float(s) for s in ladder if hi is None or s <= hi + 1e-9)
		up = [s for s in ok if s >= want - 1e-6]
		if up:
			return up[0]
		if ok:
			return ok[-1]
	return float(max(1,int(np.ceil(want - 1e-6))))


def plan(telescope,band,magnitude,snr_target,rate=None,depth_mag=None,airmass=1.2,**conditions):
	"""
	Exposure for one band of a request: the time reaching snr_target on a point source of the given magnitude from
	the telescope's detector model, within the telescope's shortest and longest exposures and the trailing limit for a
	moving target (rate in "/min), on the telescope's standard exposure times (standard()); without a magnitude, the time reaching snr_target at depth_mag; without a model for
	the band, the original magnitude relation (utilly.rough_exptime). Returns a dict with exptime (s, the standard time at or above the need),
	snr (predicted at that exposure, None without a model), snr_target and basis ('model', 'depth', 'rough'), and
	'limit' naming the cap that applied ('max', 'trail', 'min') if any.
	"""
	from .utilly import rough_exptime
	mag = magnitude if magnitude is not None else depth_mag
	det = telescope.detector if telescope.detector and band in telescope.detector.get('bands',{}) else None
	if det is not None and mag is not None:
		want = float(exptime(mag,snr_target,band,det,airmass=airmass,**conditions))
		basis = 'model' if magnitude is not None else 'depth'
	elif mag is not None:
		want = float(rough_exptime(mag))
		basis = 'rough'
	else:
		want = float(telescope.max_exptime_s)
		basis = 'depth'
	limit = None
	hi = telescope.max_exptime_s
	if telescope.max_exptime_s is not None and want > telescope.max_exptime_s:
		want, limit = float(telescope.max_exptime_s), 'max'
	if rate is not None and rate > 0 and not getattr(telescope,'nonsidereal_tracking',False):   # sidereal: cap at the trailing limit
		trail = float(telescope.max_exptime(rate,band))
		hi = trail if hi is None else min(hi,trail)
		if want > trail:
			want, limit = trail, 'trail'
	if telescope.min_exptime_s is not None and want < telescope.min_exptime_s:
		want, limit = float(telescope.min_exptime_s), 'min'
	t = standard(want,getattr(telescope,'standard_exptimes_s',None),hi)   # at or above the need, so the target S/N is reached
	t = int(t) if float(t).is_integer() else t
	pred = float(snr(mag,t,band,det,airmass=airmass,**conditions)) if (det is not None and mag is not None) else None
	return {'exptime': t,'snr': pred,'snr_target': float(snr_target),'basis': basis,'limit': limit}


def snr_for(cfg,telescope):
	"""
	A programme's target S/N on a telescope: its telescope_snr entry for the telescope (a number, or per band
	{band: S/N} with the programme's snr for bands not listed), else snr.
	"""
	v = (cfg.get('telescope_snr') or {}).get(telescope.name,cfg['snr'])
	return {**{'default': cfg['snr']},**v} if isinstance(v,dict) else v


def bands_for(cfg,telescope):
	"""A programme's bands on a telescope: its telescope_filters entry for the telescope, else filters, else filter."""
	return (cfg.get('telescope_filters') or {}).get(telescope.name) or cfg.get('filters') or [cfg['filter']]


def exposures(telescope,bands,magnitude,snr_target,count=None,block_s=None,rate=None,depth_mag=None,**conditions):
	"""
	The exposure list of a request over bands, each from plan(); count per band, or as many as fit the band's share of
	block_s (block_s split equally between the bands) with the readout. Every exposure carries its predicted and target
	S/N and the basis of its time.
	"""
	out = []
	share = block_s / max(len(bands),1) if block_s is not None else None
	for b in bands:
		b = telescope.band_map.get(b,b)   # a band the telescope does not have, in its nearest band (telescopes.json band_map)
		target = snr_target.get(b,snr_target.get('default')) if isinstance(snr_target,dict) else snr_target
		p = plan(telescope,b,magnitude,target,rate=rate,depth_mag=depth_mag,**conditions)
		n = count if count is not None else max(1,int(share // (p['exptime'] + telescope.readout_s)))
		out.append({'filter': b,'exptime': p['exptime'],'count': int(n),'snr': p['snr'],'snr_target': p['snr_target'],'basis': p['basis'],'limit': p['limit']})
	return out
