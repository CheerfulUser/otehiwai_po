"""
Site and telescope models: target positions on a time grid (vectorised), the Sun and Moon, the night and the
telescope overheads.
"""
import json
import os
import numpy as np
from astropy.time import Time
from astropy.coordinates import EarthLocation, AltAz, SkyCoord, FK5, get_body
import astropy.units as u

package_directory = os.path.dirname(os.path.abspath(__file__))


def load_config(name):
	"""
	A configuration file from the package data folder.
	"""
	return json.load(open(os.path.join(package_directory,'data',name)))


class Telescope():
	def __init__(self,name='moa',config=None):
		"""
		Telescope and site from telescopes.json (or a dict of the same layout).
		"""
		c = config or load_config('telescopes.json')
		s = c['site']
		t = c['telescopes'][name]
		self.name = name
		self.config = t
		self.lat = s['lat_deg']
		self.lon = s['lon_deg']
		self.mpc_code = s.get('mpc_code')
		self.location = EarthLocation(lat=s['lat_deg'] * u.deg,lon=s['lon_deg'] * u.deg,height=s['height_m'] * u.m)
		for k in ('filters','min_alt_deg','max_airmass','sun_max_alt_deg','min_moon_deg','readout_s','slew_deg_s',
				  'settle_s','pixel_scale_arcsec','fov_deg2','max_trail_arcsec','closure','moon_slit','max_exptime_s','min_exptime_s','standard_exptimes_s','sky_flats','dome','nonsidereal_tracking','slew_axes_deg_s','science_min_alt_deg','field_margin_deg',
				  'detector'):
			setattr(self,k,t.get(k))
		self.band_map = t.get('band_map') or {}
		# a raised windshield blocks the sky below its own altitude limit (telescopes.json 'windshield')
		self.windshield = t.get('windshield')
		if self.windshield and self.windshield.get('state') == 'up':
			lim = float(self.windshield['min_alt_deg_up'])
			self.min_alt_deg = max(self.min_alt_deg or 0.0,lim)
			if self.science_min_alt_deg is not None:
				self.science_min_alt_deg = max(self.science_min_alt_deg,lim)
		self._filter_change = t.get('filter_change_s',{})

	def filter_time(self,f0,f1):
		"""
		Seconds to change filter from f0 to f1 (0 if the same or unknown start).
		"""
		if f0 is None or f0 == f1:
			return 0.0
		fc = self._filter_change
		return float(fc.get(f'{f0}-{f1}',fc.get(f'{f1}-{f0}',fc.get('default',0))))

	def slew_time(self,alt0,az0,alt1,az1):
		"""
		Seconds to slew between two alt-az positions, plus settle: with per-axis rates (telescopes.json slew_axes_deg_s)
		the longer of the azimuth move (the short way round) and the altitude move, which run together; otherwise the
		great-circle distance over slew_deg_s. Works on arrays; 0 where the start is unknown (NaN).
		"""
		ax = getattr(self,'slew_axes_deg_s',None)
		if ax:
			daz = np.abs((np.asarray(az1,dtype=float) - np.asarray(az0,dtype=float) + 180.0) % 360.0 - 180.0)
			dalt = np.abs(np.asarray(alt1,dtype=float) - np.asarray(alt0,dtype=float))
			t = np.maximum(daz / ax['az'],dalt / ax['alt'])
			return np.where(np.isfinite(t),t + self.settle_s,0.0)
		d = separation(alt0,az0,alt1,az1)
		return np.where(np.isfinite(d),d / self.slew_deg_s + self.settle_s,0.0)

	def exptime(self,mag,snr,band,**conditions):
		"""
		Exposure (s) reaching S/N snr on a point source of AB magnitude mag in band, from the detector model
		(exptime.exptime; sky_mag, fwhm_arcsec, airmass as keywords); None without a model for the band.
		"""
		if not self.detector or band not in self.detector.get('bands',{}):
			return None
		from .exptime import exptime
		return float(exptime(mag,snr,band,self.detector,**conditions))

	def snr(self,mag,exptime_s,band,**conditions):
		"""
		Predicted S/N of a point source of AB magnitude mag in exptime_s in band; None without a model.
		"""
		if not self.detector or band not in self.detector.get('bands',{}):
			return None
		from .exptime import snr
		return float(snr(mag,exptime_s,band,self.detector,**conditions))

	def max_trail(self,band=None):
		"""
		The trail (arcsec) a moving target may make in one exposure: max_trail_fwhm times the band's FWHM in the
		detector model (Ryan Ridden 2026-12-09: 'trailing less than 2fwhm is fine'), the sharpest band without one;
		max_trail_arcsec where the telescope has no FWHM model.
		"""
		f = self.config.get('max_trail_fwhm')
		bands = (self.detector or {}).get('bands',{})
		fw = [b['fwhm_arcsec'] for k, b in bands.items() if b.get('fwhm_arcsec') and (band is None or k == band)]
		return f * min(fw) if f and fw else self.max_trail_arcsec

	def max_exptime(self,rate_arcsec_min,band=None):
		"""
		Longest exposure (s) before a target moving at rate ("/min) trails more than max_trail(band).
		"""
		r = np.asarray(rate_arcsec_min,dtype=float)
		with np.errstate(divide='ignore'):
			return np.where(r > 0,60.0 * self.max_trail(band) / r,np.inf)


def cross_slit(moon_alt,moon_az,az):
	"""
	Angle (deg) of the Moon from the vertical plane through azimuth az (the dome slit's direction), measured across
	the plane: asin(cos(alt) sin(daz)). Broadcasts.
	"""
	daz = np.radians(np.asarray(moon_az) - np.asarray(az))
	return np.degrees(np.arcsin(np.cos(np.radians(moon_alt)) * np.sin(daz)))


def in_slit(telescope,moon_alt,moon_az,moon_illum,az):
	"""
	Whether the Moon shines into the slit of a dome facing azimuth az (telescope.moon_slit); all False when the zone
	is not set.
	"""
	z = telescope.moon_slit or {}
	hw = z.get('half_width_deg')
	if hw is None:
		return np.zeros(np.broadcast(np.asarray(moon_alt),np.asarray(az)).shape,dtype=bool)
	daz = (np.asarray(moon_az) - np.asarray(az) + 180) % 360 - 180
	facing = np.abs(daz) < 90
	return ((np.asarray(moon_alt) > z.get('min_moon_alt_deg',0.0)) & facing &
			(np.abs(cross_slit(moon_alt,moon_az,az)) < hw) & (np.asarray(moon_illum) >= z.get('min_illumination',0.0)))


def separation(alt0,az0,alt1,az1):
	"""
	Angular distance (deg) between alt-az (or dec-ra) positions in degrees; broadcasts.
	"""
	a0, a1 = np.radians(alt0), np.radians(alt1)
	dz = np.radians(np.asarray(az1) - np.asarray(az0))
	c = np.sin(a0) * np.sin(a1) + np.cos(a0) * np.cos(a1) * np.cos(dz)
	return np.degrees(np.arccos(np.clip(c,-1,1)))


def precess(ra,dec,mjd):
	"""
	ICRS ra, dec (deg) to the mean equinox of the date mjd (deg), vectorised.
	"""
	c = SkyCoord(np.atleast_1d(ra) * u.deg,np.atleast_1d(dec) * u.deg,frame='icrs')
	d = c.transform_to(FK5(equinox=Time(mjd,format='mjd')))
	return d.ra.deg, d.dec.deg


class NightGrid():
	def __init__(self,telescope,mjd0,mjd1,step_s=60.0):
		"""
		Time grid from mjd0 to mjd1 every step_s: local sidereal time, Sun and Moon alt-az, Moon illumination.
		"""
		self.tel = telescope
		self.step_s = step_s
		self.mjd = np.arange(mjd0,mjd1,step_s / 86400.0)
		t = Time(self.mjd,format='mjd',scale='utc',location=telescope.location)
		self.lst = t.sidereal_time('mean').deg
		frame = AltAz(obstime=t,location=telescope.location)
		sun = get_body('sun',t,telescope.location).transform_to(frame)
		moon = get_body('moon',t,telescope.location)
		self.sun_alt = sun.alt.deg
		m = moon.transform_to(frame)
		self.moon_alt, self.moon_az = m.alt.deg, m.az.deg
		self.moon_illum = 0.5 * (1 - np.cos(np.radians(moon.separation(get_body('sun',t,telescope.location)).deg)))
		self.mid = 0.5 * (mjd0 + mjd1)

	def index(self,mjd):
		"""
		Grid index at or just before mjd (clipped to the grid).
		"""
		return int(np.clip(np.floor((mjd - self.mjd[0]) * 86400.0 / self.step_s),0,len(self.mjd) - 1))

	def altaz(self,ra,dec):
		"""
		Alt and az (deg) on the grid of targets at ra, dec (deg, mean equinox of the date). ra and dec are arrays
		of shape (n,) for fixed targets or (n, len(grid)) for moving ones. Returns two (n, len(grid)) arrays.
		"""
		ra = np.asarray(ra,dtype=float)
		dec = np.asarray(dec,dtype=float)
		if ra.ndim == 1:
			ra, dec = ra[:,None], dec[:,None]
		h = np.radians(self.lst[None,:] - ra)
		d = np.radians(dec)
		lat = np.radians(self.tel.lat)
		alt = np.arcsin(np.sin(d) * np.sin(lat) + np.cos(d) * np.cos(lat) * np.cos(h))
		az = np.arctan2(-np.cos(d) * np.sin(h),np.sin(d) * np.cos(lat) - np.cos(d) * np.sin(lat) * np.cos(h))
		alt = np.degrees(alt) * np.ones_like(h)
		return alt, np.degrees(az) % 360.0


def night_bounds(telescope,date,sun_alt=None,step_s=60.0):
	"""
	Start and end (mjd) of the night that begins on the local evening of date ('YYYY-MM-DD'): the Sun below
	sun_alt (default the telescope's limit), searched from local noon to the next local noon.
	"""
	sun_alt = telescope.sun_max_alt_deg if sun_alt is None else sun_alt
	noon = Time(date + 'T12:00:00',scale='utc').mjd - telescope.lon / 360.0
	m = np.arange(noon,noon + 1,step_s / 86400.0)
	t = Time(m,format='mjd',location=telescope.location)
	alt = get_body('sun',t,telescope.location).transform_to(AltAz(obstime=t,location=telescope.location)).alt.deg
	dark = np.where(alt < sun_alt)[0]
	if not len(dark):
		return None, None
	return float(m[dark[0]]), float(m[dark[-1]] + step_s / 86400.0)
