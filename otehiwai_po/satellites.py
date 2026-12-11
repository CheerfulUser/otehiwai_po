"""
Earth-satellite propagation, apparent visual magnitudes, detector streak S/N, field-crossing checks (avoidance and
contamination flagging), and pass prediction for satellite targeting.

Orbital elements and intrinsic standard magnitudes M0 (at 1,000 km range and 0 deg solar phase angle) come from
MJO_VIEWER/satellites/catalog.json (written by mjo_feeds satellites.py from CelesTrak OMM GP and McCants QuickSat /
Mallama et al. 2023, 2024). Propagation uses the C++ vectorised SatrecArray in python-sgp4.
"""
import json
import math
import os
import numpy as np
from astropy.time import Time
from .exptime import _band

DAY = 86400.0
EARTH_R_KM = 6378.137
EARTH_FLATTENING = 1.0 / 298.257223563
OMEGA_EARTH_RAD_S = 7.2921150e-5
ARCSEC_PER_RAD = 206264.80624709636
K_V_MAG_AIRMASS = 0.13   # Collier (1982) mean Mt John V extinction

_CATALOG_CACHE = {}


def airmass_ky(alt_deg):
	"""Kasten & Young (1989) optical airmass, finite to the horizon."""
	h = np.maximum(np.asarray(alt_deg,dtype=float),-1.0)
	return np.minimum(40.0,1.0 / np.maximum(0.025,np.sin(np.radians(h)) + 0.50572 * np.power(h + 6.07995,-1.6364)))


def streak_snr(mag_above_atm,exptime_s,rate_arcsec_s,band,det,sky_mag=None,fwhm_arcsec=None,airmass=1.2):
	"""
	Per-PSF-element signal-to-noise ratio, stationary-equivalent apparent magnitude, and PSF dwell time (s) of a
	satellite moving across the detector at rate_arcsec_s ("/s) during an exposure of exptime_s (s).

	mag_above_atm is the satellite's apparent AB/V magnitude outside the atmosphere; _band() applies the band's
	atmospheric extinction k * (airmass - 1) to zp0. When rate_arcsec_s == 0, dwell_s == exptime_s and this reduces
	identically to exptime.snr().
	"""
	zp, sky, n_eff, rn, g = _band(det,band,sky_mag,fwhm_arcsec,airmass)
	fw = det['bands'][band]['fwhm_arcsec'] if fwhm_arcsec is None else fwhm_arcsec
	t = np.asarray(exptime_s,dtype=float)
	w = np.maximum(np.asarray(rate_arcsec_s,dtype=float),0.0)
	# Gaussian PSF peak cross-track profile integral sqrt(pi / (4 ln 2)) * FWHM / w = 1.064467 * FWHM / w
	with np.errstate(divide='ignore'):
		t_cross = np.where(w > 1e-6,1.0644670194312262 * fw / w,t)
	dwell = np.minimum(t,t_cross)
	mag_arr = np.asarray(mag_above_atm,dtype=float)
	S = dwell * 10.0 ** (-0.4 * (mag_arr - zp))
	snr_val = S / np.sqrt(S / g + n_eff * (sky * t / g + rn ** 2))
	k_band = det['bands'][band].get('k_mag_per_airmass') or K_V_MAG_AIRMASS
	mag_obs = mag_arr + k_band * (airmass - 1.0)
	eff_mag = mag_obs - 2.5 * np.log10(np.maximum(dwell / np.maximum(t,1e-6),1e-12))
	return snr_val, eff_mag, dwell


def sun_eci_km(mjd):
	"""Low-precision geocentric equatorial Sun vector (km) at MJD array (accurate to ~0.01 deg; Astronomical Almanac)."""
	mjd = np.asarray(mjd,dtype=float)
	n = mjd - 51544.5
	L = np.radians((280.460 + 0.9856474 * n) % 360.0)
	g = np.radians((357.528 + 0.9856003 * n) % 360.0)
	lam = L + np.radians(1.915 * np.sin(g) + 0.020 * np.sin(2.0 * g))
	eps = np.radians(23.439 - 0.0000004 * n)
	r_au = 1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2.0 * g)
	r_km = r_au * 149597870.7
	return np.stack([r_km * np.cos(lam),r_km * np.cos(eps) * np.sin(lam),r_km * np.sin(eps) * np.sin(lam)],axis=-1)


def gmst_rad(mjd):
	"""Greenwich Mean Sidereal Time (rad) from MJD (UT1 ~ UTC)."""
	T = (np.asarray(mjd,dtype=float) - 51544.5) / 36525.0
	deg = (280.46061837 + 360.98564736629 * (np.asarray(mjd,dtype=float) - 51544.5)
		   + 0.000387933 * T ** 2 - (T ** 3) / 38710000.0) % 360.0
	return np.radians(deg)


def site_teme(lat_deg,lon_deg,height_m,mjd):
	"""
	Observer position r_obs (km), inertial velocity v_obs (km/s), and local East, North, Up unit vectors in TEME for an
	array of MJD times. Shapes: (len(mjd), 3).
	"""
	lat = math.radians(lat_deg)
	lon = math.radians(lon_deg)
	alt_km = height_m / 1000.0
	e2 = EARTH_FLATTENING * (2.0 - EARTH_FLATTENING)
	slat, clat = math.sin(lat), math.cos(lat)
	N = EARTH_R_KM / math.sqrt(1.0 - e2 * slat * slat)
	rho_xy = (N + alt_km) * clat
	rho_z = (N * (1.0 - e2) + alt_km) * slat

	lst = gmst_rad(mjd) + lon
	cl, sl = np.cos(lst), np.sin(lst)
	z0 = np.zeros_like(cl)

	r_obs = np.stack([rho_xy * cl,rho_xy * sl,np.full_like(cl,rho_z)],axis=-1)
	v_obs = np.stack([-OMEGA_EARTH_RAD_S * rho_xy * sl,OMEGA_EARTH_RAD_S * rho_xy * cl,z0],axis=-1)
	e_hat = np.stack([-sl,cl,z0],axis=-1)
	n_hat = np.stack([-slat * cl,-slat * sl,np.full_like(cl,clat)],axis=-1)
	u_hat = np.stack([clat * cl,clat * sl,np.full_like(cl,slat)],axis=-1)
	return r_obs, v_obs, e_hat, n_hat, u_hat


def sunlit_fraction(r_sat_km,r_sun_km):
	"""
	Conical umbra/penumbra solar illumination fraction [0..1] for satellite positions r_sat_km (..., 3) and Sun vectors
	r_sun_km (..., 3). 1.0 = full sunlight, 0.0 = inside Earth's umbra.
	"""
	s_norm = np.linalg.norm(r_sun_km,axis=-1,keepdims=True)
	s_hat = r_sun_km / np.maximum(s_norm,1.0)
	# Projection onto anti-solar shadow axis
	proj = -np.sum(r_sat_km * s_hat,axis=-1)
	perp = np.linalg.norm(r_sat_km + proj[...,None] * s_hat,axis=-1)
	# Solar half-angle ~ 0.00465 rad -> umbral and penumbral cone radii at distance proj
	r_umbra = EARTH_R_KM - 0.00465 * np.maximum(proj,0.0)
	r_penum = EARTH_R_KM + 0.00465 * np.maximum(proj,0.0)
	lit = np.where(proj <= 0.0,1.0,np.clip((perp - r_umbra) / np.maximum(r_penum - r_umbra,1e-3),0.0,1.0))
	return lit


def apparent_mag_above_atm(std_mag_1000km,range_km,r_sat_km,r_obs_km,r_sun_km,f_sun):
	"""
	Apparent magnitude outside the atmosphere from M0 (at 1,000 km and 0 deg phase), topocentric slant range (km),
	diffuse-sphere phase function, and penumbral illumination f_sun. Returns +99 where eclipsed (f_sun <= 1e-4).
	"""
	rho_vec = r_sat_km - r_obs_km
	rho_hat = rho_vec / np.maximum(range_km[...,None],1e-3)
	to_sun = r_sun_km - r_sat_km
	to_sun_hat = to_sun / np.maximum(np.linalg.norm(to_sun,axis=-1,keepdims=True),1.0)
	# Phase angle alpha = angle(Sun - sat - observer): 0 when fully lit (observer between Sun and sat)
	cos_alpha = np.clip(np.sum(to_sun_hat * (-rho_hat),axis=-1),-1.0,1.0)
	alpha = np.arccos(cos_alpha)
	phi = (np.sin(alpha) + (np.pi - alpha) * cos_alpha) / np.pi
	flux = np.maximum(phi * f_sun,1e-8)
	mag = std_mag_1000km + 5.0 * np.log10(np.maximum(range_km,1.0) / 1000.0) - 2.5 * np.log10(flux)
	return np.where(f_sun > 1e-4,mag,99.0)


def _row_to_satrec(row):
	"""Build an sgp4.api.Satrec from either a compact catalog.json tuple or a CelesTrak OMM dict."""
	from sgp4.api import Satrec
	from sgp4 import omm
	if isinstance(row,dict):
		d = dict(row)
		nid = int(d['NORAD_CAT_ID'])
		name = str(d.get('OBJECT_NAME') or f'NORAD {nid}').strip()
		oid = str(d.get('OBJECT_ID') or '').strip()
		cat = str(d.get('category') or 'other')
		mag0 = float(d.get('std_mag_1000km',6.0))
	else:
		nid, name, oid, cat, mag0 = int(row[0]), str(row[1]), str(row[2]), str(row[3]), float(row[4])
		d = {
			'OBJECT_NAME': name,'OBJECT_ID': oid,'NORAD_CAT_ID': nid,
			'EPOCH': row[6],'MEAN_MOTION': row[7],'ECCENTRICITY': row[8],
			'INCLINATION': row[9],'RA_OF_ASC_NODE': row[10],'ARG_OF_PERICENTER': row[11],
			'MEAN_ANOMALY': row[12],'EPHEMERIS_TYPE': 0,'CLASSIFICATION_TYPE': 'U',
			'ELEMENT_SET_NO': 999,'REV_AT_EPOCH': 0,'BSTAR': row[13],
			'MEAN_MOTION_DOT': row[14],'MEAN_MOTION_DDOT': row[15]
		}
	ep = str(d['EPOCH']).strip().rstrip('Z')
	if '.' not in ep:
		ep += '.000000'
	d['EPOCH'] = ep
	sat = Satrec()
	omm.initialize(sat,d)
	return sat, nid, name, oid, cat, mag0


def _tle_checksum(line68):
	s = 0
	for ch in line68[:68]:
		if '0' <= ch <= '9':
			s += ord(ch) - 48
		elif ch == '-':
			s += 1
	return f'{line68[:68]}{s % 10}'


def export_sat_tle(sat,norad_id,name='',object_id=''):
	"""
	Export standard 69-character NORAD Two-Line Element lines (tle_line1, tle_line2) and ISO UTC epoch from an
	initialized sgp4.api.Satrec, with an Alpha-5 / high-NORAD fallback if sgp4.exporter.export_tle overflows.
	"""
	epoch_utc = Time(sat.jdsatepoch,sat.jdsatepochF,format='jd').isot[:19] + 'Z'
	try:
		from sgp4.exporter import export_tle
		l1, l2 = export_tle(sat)
		return l1, l2, epoch_utc
	except Exception:
		nid5 = f'{int(norad_id) % 100000:05d}'
		dt = Time(sat.jdsatepoch,sat.jdsatepochF,format='jd').datetime
		yr2 = dt.year % 100
		doy = (dt - dt.replace(month=1,day=1,hour=0,minute=0,second=0,microsecond=0)).total_seconds() / DAY + 1.0
		desg = str(object_id or '').replace('-','')[:8].ljust(8)
		inc = math.degrees(sat.inclo) % 180.0
		raan = math.degrees(sat.nodeo) % 360.0
		ecc = f'{min(max(sat.ecco,0.0),0.9999999):.7f}'[2:]
		argp = math.degrees(sat.argpo) % 360.0
		ma = math.degrees(sat.mo) % 360.0
		mm = sat.no_kozai * 1440.0 / (2.0 * math.pi)
		l1_raw = f'1 {nid5}U {desg} {yr2:02d}{doy:012.8f}  .00000000  00000-0  00000-0 0  999'
		l2_raw = f'2 {nid5} {inc:8.4f} {raan:8.4f} {ecc} {argp:8.4f} {ma:8.4f} {mm:11.8f}    0'
		return _tle_checksum(l1_raw), _tle_checksum(l2_raw), epoch_utc


class SatelliteCatalog():
	def __init__(self,rows,updated_utc=None):
		"""Vectorised SGP4 catalogue built from compact catalog.json tuples or CelesTrak OMM dicts."""
		from sgp4.api import SatrecArray
		sats, nids, names, oids, cats, mags = [], [], [], [], [], []
		for r in rows:
			try:
				sat, nid, nm, oid, cat, m0 = _row_to_satrec(r)
			except Exception:
				continue
			sats.append(sat); nids.append(nid); names.append(nm); oids.append(oid); cats.append(cat); mags.append(m0)
		self.sats = sats
		self.array = SatrecArray(sats) if sats else None
		self.norad_id = np.array(nids,dtype=int)
		self.name = np.array(names,dtype=object)
		self.object_id = np.array(oids,dtype=object)
		self.category = np.array(cats,dtype=object)
		self.std_mag = np.array(mags,dtype=float)
		self.updated_utc = updated_utc

	def __len__(self):
		return len(self.sats)

	def subset(self,idx):
		idx = np.asarray(idx,dtype=int)
		from sgp4.api import SatrecArray
		sub = SatelliteCatalog.__new__(SatelliteCatalog)
		sub.sats = [self.sats[i] for i in idx]
		sub.array = SatrecArray(sub.sats) if sub.sats else None
		sub.norad_id = self.norad_id[idx]
		sub.name = self.name[idx]
		sub.object_id = self.object_id[idx]
		sub.category = self.category[idx]
		sub.std_mag = self.std_mag[idx]
		sub.updated_utc = self.updated_utc
		return sub

	def propagate_topocentric(self,telescope,mjd):
		"""
		Propagate all satellites in this catalogue onto MJD array -> dict of (N_sat, N_t) arrays:
		ra_deg, dec_deg, alt_deg, az_deg, range_km, rate_ra_arcsec_s, rate_dec_arcsec_s, rate_arcsec_s,
		f_sun, mag_above_atm, ok.
		"""
		mjd = np.atleast_1d(np.asarray(mjd,dtype=float))
		nt = len(mjd)
		ns = len(self.sats)
		if ns == 0:
			z = np.zeros((0,nt))
			return {'ra_deg': z,'dec_deg': z,'alt_deg': z,'az_deg': z,'range_km': z,'rate_ra_arcsec_s': z,
					'rate_dec_arcsec_s': z,'rate_arcsec_s': z,'f_sun': z,'mag_above_atm': z,'ok': np.zeros((0,nt),bool)}
		jd = np.full(nt,2400000.5)
		e, r, v = self.array.sgp4(jd,mjd)
		ok = (e == 0) & np.all(np.isfinite(r),axis=-1)
		r = np.where(ok[...,None],r,0.0)
		v = np.where(ok[...,None],v,0.0)

		height_m = float(telescope.location.height.to_value('m'))
		r_obs, v_obs, e_hat, n_hat, u_hat = site_teme(telescope.lat,telescope.lon,height_m,mjd)
		r_sun = sun_eci_km(mjd)

		rho = r - r_obs[None,:,:]
		drho = v - v_obs[None,:,:]
		rng = np.maximum(np.linalg.norm(rho,axis=-1),1.0)
		u_los = rho / rng[...,None]

		# Topocentric equatorial (TEME ~ equinox of date; matches precessed pointing to < 0.05 deg, or ICRS within ~0.15 deg)
		dec_rad = np.arcsin(np.clip(u_los[...,2],-1.0,1.0))
		ra_rad = np.arctan2(u_los[...,1],u_los[...,0]) % (2.0 * np.pi)

		# Angular rates in inertial sky (sidereal tracking frame)
		radial_v = np.sum(drho * u_los,axis=-1,keepdims=True)
		v_trans = drho - radial_v * u_los
		rate_tot = (np.linalg.norm(v_trans,axis=-1) / rng) * ARCSEC_PER_RAD

		# Project transverse velocity onto local RA (east on sky) and Dec (north on sky) unit vectors
		cr, sr = np.cos(ra_rad), np.sin(ra_rad)
		cd, sd = np.cos(dec_rad), np.sin(dec_rad)
		e_ra = np.stack([-sr,cr,np.zeros_like(cr)],axis=-1)
		e_dec = np.stack([-sd * cr,-sd * sr,cd],axis=-1)
		rate_ra = (np.sum(v_trans * e_ra,axis=-1) / rng) * ARCSEC_PER_RAD
		rate_dec = (np.sum(v_trans * e_dec,axis=-1) / rng) * ARCSEC_PER_RAD

		# Topocentric horizon alt/az
		top_e = np.sum(rho * e_hat[None,:,:],axis=-1)
		top_n = np.sum(rho * n_hat[None,:,:],axis=-1)
		top_u = np.sum(rho * u_hat[None,:,:],axis=-1)
		alt_deg = np.degrees(np.arcsin(np.clip(top_u / rng,-1.0,1.0)))
		az_deg = np.degrees(np.arctan2(top_e,top_n)) % 360.0

		fsun = sunlit_fraction(r,r_sun[None,:,:])
		mag0 = self.std_mag[:,None]
		mag_above = apparent_mag_above_atm(mag0,rng,r,r_obs[None,:,:],r_sun[None,:,:],fsun)
		return {
			'ra_deg': np.degrees(ra_rad),
			'dec_deg': np.degrees(dec_rad),
			'alt_deg': alt_deg,
			'az_deg': az_deg,
			'range_km': rng,
			'rate_ra_arcsec_s': rate_ra,
			'rate_dec_arcsec_s': rate_dec,
			'rate_arcsec_s': rate_tot,
			'f_sun': fsun,
			'mag_above_atm': mag_above,
			'ok': ok
		}


def load_viewer_catalog(viewer,prefer_full=True):
	"""Load and cache SatelliteCatalog from <viewer>/satellites/catalog.json (fallback bright.json); None if absent."""
	if not viewer:
		return None
	names = ('catalog.json','bright.json') if prefer_full else ('bright.json','catalog.json')
	path = next((os.path.join(viewer,'satellites',n) for n in names if os.path.exists(os.path.join(viewer,'satellites',n))),None)
	if not path:
		return None
	try:
		st = os.stat(path).st_mtime_ns
	except OSError:
		return None
	cached = _CATALOG_CACHE.get(path)
	if cached and cached[0] == st:
		return cached[1]
	try:
		data = json.load(open(path))
		cat = SatelliteCatalog(data.get('satellites',[]),updated_utc=data.get('updated_utc'))
		_CATALOG_CACHE.clear()
		_CATALOG_CACHE[path] = (st,cat)
		return cat
	except Exception:
		return cached[1] if cached else None


def _iso_mjd(mjd):
	return Time(float(mjd),format='mjd').isot[:19] + 'Z'


def check_block_satellites(catalog,telescope,ra_deg,dec_deg,mjd_start,exposures,avoid_snr=50.0,flag_snr=0.25,
						   record_all_sunlit=True,margin_deg=0.08,max_hold_s=25.0,
						   target_rate_ra_s=0.0,target_rate_dec_s=0.0,exclude_norad=None):
	"""
	Evaluate all sunlit satellites crossing the telescope's square FoV around (ra_deg, dec_deg) across a sequence of
	(filter, exptime_s) exposures starting at mjd_start (first exposure shutter open).

	Returns dict:
	  bright_crossings: list of crossings with streak_snr >= avoid_snr
	  faint_crossings:  list of crossings with streak_snr < avoid_snr (allowed, flagged as possible contamination)
	  all_crossings:    bright + faint sorted by enter_utc
	  possible_satellite_contamination: bool (any crossing during the block)
	  hold_s:           recommended shutter delay (<= max_hold_s) if waiting clears a bright crossing in exposure 1; 0 otherwise
	  blocked:          bool (a bright crossing in exposure 1 cannot be cleared within max_hold_s, e.g. slow GEO/HEO)
	"""
	empty = {'bright_crossings': [],'faint_crossings': [],'all_crossings': [],'avoided_crossings': [],
			 'possible_satellite_contamination': False,'hold_s': 0.0,'blocked': False}
	if catalog is None or len(catalog) == 0 or not exposures or not telescope.fov_deg2:
		return empty

	# Build exposure intervals [start_s, end_s, band, exp_num] relative to mjd_start
	intervals = []
	t_cur = 0.0
	prev_f = None
	for idx_e, (band, exp_s) in enumerate(exposures,start=1):
		if idx_e > 1:
			t_cur += telescope.filter_time(prev_f,band)
		intervals.append((t_cur,t_cur + float(exp_s),band,idx_e))
		t_cur += float(exp_s) + telescope.readout_s
		prev_f = band
	total_s = max(iv[1] for iv in intervals) + max_hold_s

	# Precess J2000 target coordinates to equinox of date so TEME satellite positions match within ~1-2 arcmin
	from .observatory import precess
	ra_date, dec_date = (float(x[0]) for x in precess([ra_deg],[dec_deg],mjd_start))

	# Stage 1: coarse 15 s pre-filter across the whole catalogue
	step_coarse = 15.0
	t_coarse = np.arange(0.0,total_s + step_coarse,step_coarse)
	p_coarse = catalog.propagate_topocentric(telescope,mjd_start + t_coarse / DAY)
	cos_d0 = max(math.cos(math.radians(dec_date)),0.05)
	dra_c = ((p_coarse['ra_deg'] - (ra_date + target_rate_ra_s * t_coarse[None,:] / 3600.0 / cos_d0) + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec_date))
	ddec_c = p_coarse['dec_deg'] - (dec_date + target_rate_dec_s * t_coarse[None,:] / 3600.0)
	# Fastest LEO moves < 1.2 deg/s (< 9 deg from nearest 15 s sample); keep 13 deg radius margin
	half_side = 0.5 * math.sqrt(telescope.fov_deg2) + margin_deg
	near = (p_coarse['ok'] & (p_coarse['alt_deg'] > 5.0) & (p_coarse['f_sun'] > 0.01)
			& (np.hypot(dra_c,ddec_c) <= half_side + 13.0)).any(axis=1)
	if exclude_norad is not None:
		near &= (catalog.norad_id != int(exclude_norad))
	cand_idx = np.where(near)[0]
	if not len(cand_idx):
		return empty

	# Stage 2: 1.0 s propagation of nearby sunlit candidates
	sub = catalog.subset(cand_idx)
	t_fine = np.arange(0.0,total_s + 1.0,1.0)
	pf = sub.propagate_topocentric(telescope,mjd_start + t_fine / DAY)

	ra_t = ra_date + (target_rate_ra_s * t_fine / 3600.0 / max(math.cos(math.radians(dec_date)),0.05))
	dec_t = dec_date + (target_rate_dec_s * t_fine / 3600.0)
	dra = ((pf['ra_deg'] - ra_t[None,:] + 180.0) % 360.0 - 180.0) * np.cos(np.radians(dec_t[None,:]))
	ddec = pf['dec_deg'] - dec_t[None,:]
	in_fov = pf['ok'] & (pf['f_sun'] > 0.01) & (pf['alt_deg'] > 0.0) & (np.abs(dra) <= half_side) & (np.abs(ddec) <= half_side)

	det = telescope.detector
	active_rows = [s_i for s_i in range(len(sub)) if in_fov[s_i].any()]

	def _eval_intervals(offset_s):
		b_list, f_list = [], []
		for s_i in active_rows:
			for t0_s, t1_s, band, exp_num in intervals:
				mask_t = (t_fine >= t0_s + offset_s) & (t_fine <= t1_s + offset_s) & in_fov[s_i]
				if not mask_t.any():
					continue
				hits = np.where(mask_t)[0]
				k_mid = hits[len(hits) // 2]
				sep_deg = np.hypot(dra[s_i,hits],ddec[s_i,hits])
				min_sep_arcmin = float(sep_deg.min() * 60.0)
				alt_m = float(pf['alt_deg'][s_i,k_mid])
				X = float(airmass_ky(alt_m))
				mag_above = float(pf['mag_above_atm'][s_i,k_mid])
				rel_rate = float(math.hypot(pf['rate_ra_arcsec_s'][s_i,k_mid] - target_rate_ra_s,
											pf['rate_dec_arcsec_s'][s_i,k_mid] - target_rate_dec_s))
				exp_len = max(t1_s - t0_s,0.1)
				b_use = band if (det and band in det.get('bands',{})) else next(iter((det or {}).get('bands',{'R': None})))
				if det and b_use in det.get('bands',{}):
					s_snr, eff_m, _ = streak_snr(mag_above,exp_len,rel_rate,b_use,det,airmass=X)
					s_snr, eff_m = float(s_snr), float(eff_m)
					k_b = det['bands'][b_use].get('k_mag_per_airmass') or K_V_MAG_AIRMASS
					app_m = mag_above + k_b * (X - 1.0)
				else:
					app_m = mag_above + K_V_MAG_AIRMASS * (X - 1.0)
					dwell = min(exp_len,2.0 / max(rel_rate,1e-3))
					eff_m = app_m - 2.5 * math.log10(max(dwell / exp_len,1e-9))
					s_snr = 10.0 ** (-0.4 * (eff_m - 20.5)) * 5.0

				l1, l2, tle_epoch = export_sat_tle(sub.sats[s_i],int(sub.norad_id[s_i]),str(sub.name[s_i]),str(sub.object_id[s_i]))
				rec = {
					'norad_id': int(sub.norad_id[s_i]),
					'name': str(sub.name[s_i]),
					'object_id': str(sub.object_id[s_i]),
					'category': str(sub.category[s_i]),
					'tle_epoch_utc': tle_epoch,
					'tle_line1': l1,
					'tle_line2': l2,
					'tle': [str(sub.name[s_i]),l1,l2],
					'exposure': int(exp_num),
					'filter': band,
					'enter_utc': _iso_mjd(mjd_start + t_fine[hits[0]] / DAY),
					'exit_utc': _iso_mjd(mjd_start + t_fine[hits[-1]] / DAY),
					'duration_in_fov_s': round(float(max(1.0,t_fine[hits[-1]] - t_fine[hits[0]] + 1.0)),1),
					'min_sep_arcmin': round(min_sep_arcmin,2),
					'apparent_mag': round(app_m,2),
					'effective_mag': round(eff_m,2),
					'angular_rate_arcsec_s': round(rel_rate,1),
					'range_km': round(float(pf['range_km'][s_i,k_mid]),0),
					'streak_snr': round(s_snr,2)
				}
				if s_snr >= avoid_snr:
					rec['severity'] = 'avoid'
					b_list.append(rec)
				elif record_all_sunlit or s_snr >= flag_snr:
					rec['severity'] = 'flag'
					f_list.append(rec)
		return b_list, f_list

	bright, faint = _eval_intervals(0.0)
	avoided = []
	hold_s = 0.0
	blocked = False
	if bright:
		found_clear = False
		for h_try in range(1,int(max_hold_s) + 1):
			b_try, f_try = _eval_intervals(float(h_try))
			if not b_try:
				hold_s = float(h_try)
				avoided = bright
				bright, faint = [], f_try
				found_clear = True
				break
		if not found_clear:
			blocked = True

	all_c = sorted(bright + faint,key=lambda x: (x['enter_utc'],-x['streak_snr']))
	return {
		'bright_crossings': bright,
		'faint_crossings': faint,
		'all_crossings': all_c,
		'avoided_crossings': avoided,
		'possible_satellite_contamination': len(all_c) > 0,
		'hold_s': hold_s,
		'blocked': blocked
	}
