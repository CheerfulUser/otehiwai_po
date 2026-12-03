"""
MOA sky level against the Moon's position, to set MOA's Moon exclusion zones (Ryan, 2026-12-03: "for MOA this zone
should be large as data quality is very bad if moonlight directly enters the dome slit").
For every MOA exposure in the archive (telescope history frames.parquet, MOA/ALERT), chip CHIP only: sky rate (median
of the central 1024 x 1024 pixels minus the bias, per second) and non-uniformity ((90th - 10th percentile of 16 x 16
block medians over the chip) / sky), from the header the pointing (AZI, ALT), the dome azimuth (DOMEAZI, 0.1 deg; both azimuths count from south:
az = 180 - AZI),
filter and exposure time; the Sun and Moon at mid-exposure (Moon altitude, azimuth, illuminated fraction, distance
from the pointing, angle from the slit's vertical plane); the all-sky camera's cloud fraction within CLOUD_TOL_S
(allskycloud archive opacity.csv). Bias: median of the chip's 0 s darks (MOA/DARK/<year>/D*-0-*-<chip>), nearest date.
The archive is read only. Writes <out>/moa_sky.parquet.
Run: python moa_moon_sky.py --frames <frames.parquet> --archive <MJArchive/MOA> --cloud <allskycloud out> --out <dir>
"""
import argparse
import glob
import os
import re
from multiprocessing import Pool
import numpy as np
import pandas as pd

CHIP = 4
CLOUD_TOL_S = 300
SITE = (-43.985743,170.465062,1030.5)


def bias_table(archive):
	rows = []
	for p in sorted(glob.glob(os.path.join(archive,'DARK','*',f'D*-0-*-{CHIP}.fit.gz'))):
		try:
			from astropy.io import fits
			with fits.open(p) as h:
				d = h[0].data
				rows.append((pd.Timestamp(h[0].header['DATE-OBS'].strip()),float(np.median(d[512:1536,512:1536]))))
		except Exception:
			continue
	b = pd.DataFrame(rows,columns=['date','bias']).groupby('date').bias.median().reset_index()
	return b


def measure(p):
	from astropy.io import fits
	try:
		with fits.open(p) as h:
			hd = h[0].header
			d = h[0].data.astype(np.float32)
	except Exception as e:
		return {'path': p,'error': str(e)}
	ny, nx = d.shape
	c = d[ny // 2 - 512:ny // 2 + 512,nx // 2 - 512:nx // 2 + 512]
	bm = np.array([[np.median(d[i * ny // 16:(i + 1) * ny // 16,j * nx // 16:(j + 1) * nx // 16]) for j in range(16)] for i in range(16)])
	g = lambda k: hd.get(k)
	return {'path': p,'jd_start': g('JDSTART'),'exptime': g('EXPTIME'),'filter': str(g('COLOUR') or '').strip(),
			'azi': g('AZI'),'alt': g('ALT'),'domeazi': g('DOMEAZI'),'field': str(g('FIELD') or '').strip(),
			'med_center': float(np.median(c)),'p10_block': float(np.percentile(bm,10)),'p90_block': float(np.percentile(bm,90)),
			'med_block': float(np.median(bm))}


def geometry(t):
	from astropy.coordinates import EarthLocation, AltAz, get_body
	from astropy.time import Time
	import astropy.units as u
	loc = EarthLocation(lat=SITE[0] * u.deg,lon=SITE[1] * u.deg,height=SITE[2] * u.m)
	tt = Time(t,format='jd')
	fr = AltAz(obstime=tt,location=loc)
	sun, moon = get_body('sun',tt,loc), get_body('moon',tt,loc)
	s, m = sun.transform_to(fr), moon.transform_to(fr)
	illum = 0.5 * (1 - np.cos(np.radians(moon.separation(sun).deg)))
	return s.alt.deg, m.alt.deg, m.az.deg, illum


def cloud_at(cloud_dir,t_utc):
	out = np.full(len(t_utc),np.nan)
	nights = (t_utc - pd.Timedelta(hours=12) + pd.Timedelta(hours=SITE[1] / 15)).dt.strftime('%Y-%m-%d')
	for n in sorted(set(nights)):
		p = os.path.join(cloud_dir,n,'opacity.csv')
		if not os.path.exists(p):
			continue
		o = pd.read_csv(p,usecols=['utc','status','cloud_fraction'])
		o = o[o.status == 'ok']
		if not len(o):
			continue
		ot = pd.to_datetime(o.utc,utc=True).values.astype('datetime64[s]').astype(float)
		k = np.where(nights.values == n)[0]
		tk = t_utc.iloc[k].values.astype('datetime64[s]').astype(float)
		j = np.clip(np.searchsorted(ot,tk),1,len(ot) - 1)
		j = np.where(np.abs(ot[j - 1] - tk) < np.abs(ot[j] - tk),j - 1,j)
		ok = np.abs(ot[j] - tk) <= CLOUD_TOL_S
		out[k[ok]] = o.cloud_fraction.values[j[ok]]
	return out


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--frames',required=True)
	ap.add_argument('--archive',required=True)
	ap.add_argument('--cloud',required=True)
	ap.add_argument('--out',required=True)
	ap.add_argument('--procs',type=int,default=4)
	a = ap.parse_args()
	os.makedirs(a.out,exist_ok=True)
	f = pd.read_parquet(a.frames)
	paths = sorted(f[(f.telescope == 'moa') & f.path.str.contains(rf'-{CHIP}\.fit')].path.unique())
	print(len(paths),'exposures',flush=True)
	with Pool(a.procs) as pool:
		rows = pool.map(measure,paths,chunksize=8)
	d = pd.DataFrame(rows)
	print('read errors',d.get('error',pd.Series(dtype=str)).notna().sum(),flush=True)
	d = d[d.jd_start.notna()].copy()
	d['jd_mid'] = d.jd_start.astype(float) + d.exptime.astype(float) / 2 / 86400
	d['utc'] = pd.to_datetime(d.jd_mid - 2440587.5,unit='D',utc=True)
	b = bias_table(a.archive)
	bt = b.date.values.astype('datetime64[s]').astype(float)
	dt = d.utc.dt.tz_localize(None).values.astype('datetime64[s]').astype(float)
	k = np.clip(np.searchsorted(bt,dt),1,len(bt) - 1)
	k = np.where(np.abs(bt[k - 1] - dt) < np.abs(bt[k] - dt),k - 1,k)
	d['bias'] = b.bias.values[k]
	d['bias_dt_days'] = np.abs(bt[k] - dt) / 86400
	d['sky_rate'] = (d.med_center - d.bias) / d.exptime.astype(float)
	d['nonuniformity'] = (d.p90_block - d.p10_block) / (d.med_block - d.bias)
	d['sun_alt'], d['moon_alt'], d['moon_az'], d['moon_illum'] = geometry(d.jd_mid.values)
	d['az'] = (180 - d.azi.astype(float)) % 360                 # header azimuths count from south (checked against RA, Dec: 0.15 deg)
	d['dome_az'] = (180 - d.domeazi.astype(float) / 10.0) % 360  # DOMEAZI in 0.1 deg, from south (0.9 deg)
	from otehiwai_po.observatory import separation, cross_slit
	d['moon_sep'] = separation(d.alt.astype(float),d.az,d.moon_alt,d.moon_az)
	d['moon_cross_slit'] = cross_slit(d.moon_alt,d.moon_az,d.dome_az)
	d['moon_daz_slit'] = (d.moon_az - d.dome_az + 180) % 360 - 180
	d['cloud_fraction'] = cloud_at(a.cloud,d.utc)
	d.to_parquet(os.path.join(a.out,'moa_sky.parquet'))
	print(len(d),'rows; with camera cloud',d.cloud_fraction.notna().sum(),flush=True)


if __name__ == '__main__':
	main()
