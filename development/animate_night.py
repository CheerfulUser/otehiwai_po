"""
Animation of the dynamic scheduler on one replayed night (Ryan, 2026-12-03: "make an animation showing the dynamic
scheduler working with shooting holes in clouds and weather stand-downs").
Inputs: the replay of replay_moa.py (<replay dir>/<night>.json, the dynamic scheduler's blocks), the all-sky camera's
cloud maps of the night (allskycloud archive opacity.npz) and the weather record (site monitor history). The requests are
rebuilt as in the replay (replay_inputs.night_requests plus the same injected targets of opportunity).
Each frame (every --step s): the sky in alt-az (zenith at the centre, north up, east left as seen from below) with the
camera's cloud opacity; the requests the dispatcher could take then (programme colours, targets of opportunity as stars
from their arrival), MOA's current target, the Moon with its exclusion zone and the elevation limit; a status line
(observing, waiting for clear sky, or closed with the reason, stand-downs counting down) with the weather; and the night's
timeline (blocks by programme, aborted blocks outlined, closures shaded, the camera's cloud fraction, the current time).
Writes <out>.mp4. Run: python animate_night.py --archive <out dir> --history <history dir> --replay <dir> --out <file> NIGHT
"""
import argparse
import json
import os
import shutil
import subprocess
import tempfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from astropy.time import Time
from replay_inputs import night_requests
from replay_moa import inject
from otehiwai_po.dispatch import Dispatcher, DAY
from otehiwai_po.replay import ArchiveSky, WeatherRecord, mjd_s
from otehiwai_po.conditions import SkyMap, decode_plane, weather_open
from otehiwai_po.observatory import in_slit

PROG = {'look': ('LOOK comets', '#8e63c9', 'o'), 'fink': ('Fink / LSST', '#2a9d8f', 'o'), 'neo': ('NEO alert', '#e4572e', '*'),
		'fill': ('Filler (other filters, LSST fields)', '#6c8ebf', 's')}
MOA_COLOUR = '#d9af54'   # MOA-II's colour on the site monitor
NZ = 'Pacific/Auckland'


def sky_grid(n_alt=76, n_az=181):
	alt = np.linspace(15, 90, n_alt)
	az = np.linspace(0, 360, n_az)
	return np.meshgrid(az, alt)


def moon_ring(alt, az, radius):
	"""Points (az, zenith distance) radius degrees from (alt, az), clipped to above the horizon."""
	b = np.radians(np.linspace(0, 360, 181))
	la, lo, r = np.radians(alt), np.radians(az), np.radians(radius)
	a2 = np.arcsin(np.sin(la) * np.cos(r) + np.cos(la) * np.sin(r) * np.cos(b))
	z2 = lo + np.arctan2(np.sin(b) * np.sin(r) * np.cos(la), np.cos(r) - np.sin(la) * np.sin(a2))
	a2 = np.degrees(a2)
	return np.where(a2 > 0, np.radians(np.degrees(z2) % 360), np.nan), 90 - a2


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--archive', required=True)
	ap.add_argument('--history', required=True)
	ap.add_argument('--replay', required=True)
	ap.add_argument('--out', required=True)
	ap.add_argument('--step', type=float, default=120)
	ap.add_argument('--fps', type=int, default=12)
	ap.add_argument('--frames', type=int, default=0, help='render only this many frames (preview)')
	ap.add_argument('--no_encode', action='store_true', help='keep the frames (encode elsewhere)')
	ap.add_argument('night')
	a = ap.parse_args()
	rep = json.load(open(os.path.join(a.replay, f'{a.night}.json')))
	blocks = rep['blocks']['dynamic']
	tel, cfg, m0, m1, reqs = night_requests(a.night)
	d0 = Dispatcher(tel, reqs, m0, m1, cfg)
	reqs = reqs + inject(d0, tel, cfg, m0, m1, int(a.night.replace('-', '')))
	d = Dispatcher(tel, reqs, m0, m1, cfg)
	ids = [r['id'] for r in d.requests]
	sky = ArchiveSky(os.path.join(a.archive, a.night), cfg['dispatch']['sky_max_age_s'])
	dates = sorted({Time(m, format='mjd').iso[:10] for m in (m0 - 1, m0, m1)})
	wx = WeatherRecord(a.history, dates, cfg['dispatch']['weather_max_age_s'])
	sd = {'rain': cfg.get('rain_standdown_s', 0), 'wind': cfg.get('wind_standdown_s', 0)}
	cf = pd.read_csv(os.path.join(a.archive, a.night, 'opacity.csv'), usecols=['utc', 'status', 'cloud_fraction'])
	cf = cf[cf.status == 'ok']
	cf_mjd = Time(list(cf.utc), format='isot').mjd
	times = np.arange(m0, m1, a.step / DAY)
	AZ, ALT = sky_grid()

	def conditions(mjd):
		t = mjd_s(mjd)
		w = wx.state(t)
		if w is None:
			return False, ['no weather record'], None
		ok, why = weather_open(w, tel.closure, wx.since(t, tel.closure), sd)
		return ok, why, w

	closed = np.array([not conditions(m)[0] for m in times])
	busy = np.array([any(b['start_mjd'] <= m < b['end_mjd'] for b in blocks) for m in times])
	idle = ~closed & ~busy
	tmp = tempfile.mkdtemp(prefix='anim_', dir=os.path.dirname(os.path.abspath(a.out)))
	n = len(times) if not a.frames else min(a.frames, len(times))
	plt.rcParams.update({'font.size': 11})
	for k in range(n):
		mjd = times[k]
		i = d.grid.index(mjd)
		fig = plt.figure(figsize=(12, 8.2), facecolor='#0e1622')
		axs = fig.add_axes([0.02, 0.27, 0.58, 0.70], projection='polar', facecolor='#0b1e3a')
		axs.set_theta_zero_location('N')
		axs.set_theta_direction(1)        # east to the left, as seen looking up
		axs.set_ylim(0, 75)
		axs.set_yticks([30, 60, 70.5])
		axs.set_yticklabels(['60°', '30°', ''], color='#7f8fa6', fontsize=8)
		axs.set_xticks(np.radians([0, 90, 180, 270]))
		axs.set_xticklabels(['N', 'E', 'S', 'W'], color='#c7d0dc')
		axs.grid(color='#33445c', lw=0.6)
		# cloud from the camera frame at or just before this time
		kf = sky.index(mjd_s(mjd))
		if kf is not None:
			sm = SkyMap(decode_plane(sky.planes[kf]), sky.zmax, sky.t[kf])
			op = sm.sample(ALT, AZ)
			axs.pcolormesh(np.radians(AZ), 90 - ALT, np.ma.masked_invalid(op), cmap='Greys_r', vmin=0, vmax=1, alpha=0.85, shading='auto', zorder=1)
		# elevation limit and the Moon's exclusion zone
		th = np.radians(np.linspace(0, 360, 361))
		axs.plot(th, np.full_like(th, 90 - tel.min_alt_deg), color='#e4572e', lw=0.8, ls='--', zorder=2)
		ma, mz = d.grid.moon_alt[i], d.grid.moon_az[i]
		if ma > 0:
			axs.plot(np.radians(mz), 90 - ma, 'o', color='#f2f2e6', ms=11, zorder=5)
			tt, rr = moon_ring(ma, mz, tel.min_moon_deg)
			axs.plot(tt, rr, color='#f2f2e6', lw=0.8, ls=':', zorder=2)
		# requests the dispatcher could take now
		done_before = {b['id'] for b in blocks if b['complete'] and b['end_mjd'] <= mjd}
		for j, r in enumerate(d.requests):
			if not d.static[j, i] or r['id'] in done_before or (r.get('created') or -np.inf) > mjd:
				continue
			name, col, mk = PROG[r['programme']]
			axs.plot(np.radians(d.az[j, i]), 90 - d.alt[j, i], mk, color=col, ms=(13 if mk == '*' else 5), mec='#0b1e3a', mew=0.6, alpha=0.95, zorder=4)
		# the current block
		cur = [b for b in blocks if b['start_mjd'] <= mjd < b['end_mjd']]
		ok, why, w = conditions(mjd)
		if cur:
			b = cur[0]
			j = ids.index(b['id'])
			name, col, mk = PROG[b['programme']]
			axs.plot(np.radians(d.az[j, i]), 90 - d.alt[j, i], 'o', ms=24, mfc='none', mec='#0b0f17', mew=5.0, zorder=6)
			axs.plot(np.radians(d.az[j, i]), 90 - d.alt[j, i], 'o', ms=24, mfc='none', mec=MOA_COLOUR, mew=2.6, zorder=6)
			axs.annotate(b['name'], (np.radians(d.az[j, i]), 90 - d.alt[j, i]), xytext=(15, 10), textcoords='offset points', color=MOA_COLOUR, fontsize=10, weight='bold', zorder=7,
						 bbox=dict(boxstyle='round,pad=0.2', fc='#0b0f17', ec='none', alpha=0.75))
			status, scol = f"Observing {b['name']} ({name})", col
		elif not ok:
			status, scol = 'Closed: ' + '; '.join(why), '#ff8a65'
		else:
			status, scol = 'Open: no target clear for its next exposure, waiting', '#c7d0dc'
		# text panel
		tl = pd.Timestamp(Time(mjd, format='mjd').datetime).tz_localize('UTC').tz_convert(NZ)
		fig.text(0.64, 0.92, 'MOA-II dynamic scheduler', color='white', fontsize=17, weight='bold')
		fig.text(0.64, 0.875, f"Night of {a.night} (replay), {tl:%H:%M} NZDT", color='#c7d0dc', fontsize=12)
		fig.text(0.64, 0.80, status, color=scol, fontsize=12, wrap=True)
		if w is not None:
			fig.text(0.64, 0.73, f"Wind {w.get('wind_speed_kmh', 0):.0f} km/h (limit {tel.closure.get('wind_speed_kmh')}), gusts {w.get('wind_gust_kmh', 0):.0f}\n"
					 f"Humidity {w.get('humidity_pct', 0):.0f} % (limit {tel.closure.get('humidity_pct')}), rain {w.get('rain_rate_mm_h', 0):.1f} mm/h", color='#c7d0dc', fontsize=11)
		if kf is not None:
			fig.text(0.64, 0.69, f"All-sky camera {pd.Timestamp(sky.t[kf], unit='s', tz='UTC').tz_convert(NZ):%H:%M}: cloud over {100 * cf.cloud_fraction.values[np.argmin(np.abs(cf_mjd - mjd))]:.0f} % of the sky", color='#c7d0dc', fontsize=11)
		else:
			fig.text(0.64, 0.69, 'All-sky camera: no dark frame (twilight)', color='#7f8fa6', fontsize=11)
		y = 0.60
		for key, (name, col, mk) in PROG.items():
			fig.text(0.665, y, name, color='#c7d0dc', fontsize=11)
			fig.patches.append(plt.Circle((0.652, y + 0.008), 0.006, color=col, transform=fig.transFigure, figure=fig))
			y -= 0.04
		fig.text(0.64, y, 'Gold ring: MOA-II pointing\nDotted: Moon zone (60°)   Dashed: elevation limit (19.5°)\nCloud from the all-sky camera (white = opaque)',
				 color='#7f8fa6', fontsize=9, va='top')
		# timeline
		axt = fig.add_axes([0.06, 0.06, 0.9, 0.15], facecolor='#13233a')
		hrs = (times - m0) * 24
		def spans(mask):
			m = mask.astype(int)
			return zip(np.where(np.diff(np.r_[0, m]) == 1)[0], np.where(np.diff(np.r_[m, 0]) == -1)[0])
		for s0, s1 in spans(closed):
			axt.axvspan(hrs[s0], hrs[s1] + a.step / 3600, color='#6b2a2a', alpha=0.9, lw=0)
		for s0, s1 in spans(idle):
			axt.axvspan(hrs[s0], hrs[s1] + a.step / 3600, ymin=0.5, ymax=0.98, color='#4a5568', alpha=0.9, lw=0)
		for b in blocks:
			name, col, mk = PROG[b['programme']]
			x0, xe, x1 = ((b[k] - m0) * 24 for k in ('start_mjd', 'first_exp_mjd', 'end_mjd'))
			axt.add_patch(Rectangle((x0, 0.55), max(xe - x0, 0), 0.4, color=col, alpha=0.45, lw=0))
			axt.add_patch(Rectangle((xe, 0.55), max(x1 - xe, 0), 0.4, color=col, alpha=1.0, lw=0))
		axt.plot((cf_mjd - m0) * 24, 0.5 * cf.cloud_fraction.values, color='#c7d0dc', lw=1)
		axt.axvline((mjd - m0) * 24, color='white', lw=1.5)
		axt.set_xlim(0, hrs[-1])
		axt.set_ylim(0, 1)
		axt.set_yticks([])
		ticks = np.arange(0, hrs[-1] + 0.01, 1.0)
		axt.set_xticks(ticks)
		axt.set_xticklabels([f"{(pd.Timestamp(Time(m0, format='mjd').datetime).tz_localize('UTC').tz_convert(NZ) + pd.Timedelta(hours=h)):%H:%M}" for h in ticks], color='#c7d0dc', fontsize=9)
		axt.tick_params(colors='#7f8fa6')
		for sp in axt.spines.values():
			sp.set_color('#33445c')
		axt.text(0.003, 1.08, 'Blocks: light = slew and filter change, full = exposures and readout   Grey: open, no target clear   Red: closed (weather or stand-down)   Line: camera cloud fraction',
				 transform=axt.transAxes, color='#7f8fa6', fontsize=9)
		fig.savefig(os.path.join(tmp, f'f{k:04d}.png'), dpi=100, facecolor=fig.get_facecolor())
		plt.close(fig)
	if a.frames:
		shutil.copy(os.path.join(tmp, 'f0000.png'), a.out.replace('.mp4', '_first.png'))
	if a.no_encode:
		print('frames in', tmp, n, 'frames')
		return
	subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(a.fps), '-i', os.path.join(tmp, 'f%04d.png'), '-c:v', 'libx264',
					'-pix_fmt', 'yuv420p', '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', a.out], check=True)
	shutil.rmtree(tmp)
	print(a.out, n, 'frames')


if __name__ == '__main__':
	main()
