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
