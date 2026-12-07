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
import matplotlib.colors
import matplotlib.lines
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

PROG = {'look': ('LOOK comets', '#8e63c9', 'o'), 'fink': ('Fink / LSST', '#2a9d8f', 'o'), 'neo': ('NEO alert (simulated)', '#e4572e', '*'),
		'lsst_shadow': ('LSST shadow survey', '#6c8ebf', 's')}
MOA_COLOUR = '#d9af54'   # MOA-II's colour on the site monitor
NZ = 'Pacific/Auckland'
RMAX = 75.0                 # the camera maps reach 15 deg altitude
BG, PANEL, TEXT, DIM = '#0f1724', '#16233a', '#e8edf3', '#a9b4c2'
DOME = {'open': '#2f7d57', 'standdown': '#c8891f', 'closed': '#b23b3b'}
CLOUD_CMAP = matplotlib.colors.LinearSegmentedColormap.from_list('cloud', ['#0d2a52', '#5d7391', '#c4ceda'])


def xy(alt, az):
	"""Sky position to the map plane (degrees from the zenith; north up, east left as seen from below)."""
	r = 90.0 - np.asarray(alt, dtype=float)
	a = np.radians(np.asarray(az, dtype=float))
	return -r * np.sin(a), r * np.cos(a)


def sky_image(sm, n=360, rmax=RMAX):
	"""Cloud opacity on an n x n grid of the map plane (NaN outside the camera's view)."""
	g = np.linspace(-rmax, rmax, n)
	X, Y = np.meshgrid(g, g)
	r = np.hypot(X, Y)
	az = np.degrees(np.arctan2(-X, Y)) % 360
	alt = 90.0 - r
	op = sm.sample(alt, az)
	op[r > rmax] = np.nan
	return op


def zone(alt, az, radius, n=361):
	"""Outline (map plane) of the sky within radius degrees of (alt, az), as a closed polygon."""
	b = np.radians(np.linspace(0, 360, n))
	la, lo, rr = np.radians(alt), np.radians(az), np.radians(radius)
	a2 = np.arcsin(np.sin(la) * np.cos(rr) + np.cos(la) * np.sin(rr) * np.cos(b))
	z2 = lo + np.arctan2(np.sin(b) * np.sin(rr) * np.cos(la), np.cos(rr) - np.sin(la) * np.sin(a2))
	return xy(np.degrees(a2), np.degrees(z2) % 360)


def reason_text(r):
	"""Closure reason in words: 'humidity_pct 98 > 95' -> 'Humidity 98 %, closes above 95 %'."""
	import re
	m = re.match(r'(\w+) ([\d.]+) > ([\d.]+)', r)
	if m:
		name, unit = {'wind_speed_kmh': ('Wind', ' km/h'), 'wind_gust_kmh': ('Gusts', ' km/h'), 'humidity_pct': ('Humidity', ' %')}.get(m.group(1), (m.group(1), ''))
		return f'{name} {float(m.group(2)):.0f}{unit}, closes above {float(m.group(3)):.0f}{unit}'
	m = re.match(r'rain ([\d.]+) mm/h', r)
	if m:
		return f'Rain {float(m.group(1)):.1f} mm/h'
	return r[0].upper() + r[1:]


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--archive', required=True)
	ap.add_argument('--history', required=True)
	ap.add_argument('--replay', required=True)
	ap.add_argument('--out', required=True)
	ap.add_argument('--step', type=float, default=120)
	ap.add_argument('--fps', type=int, default=12)
	ap.add_argument('--no_encode', action='store_true', help='keep the frames (encode elsewhere)')
	ap.add_argument('--at', type=float, nargs='*', help='render only frames at these minutes after the night starts (previews)')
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
	n = len(times)
	plt.rcParams.update({'font.size': 13, 'font.family': 'DejaVu Sans'})
	state = []   # dome per frame: open / standdown / closed
	for m in times:
		ok_, why_, _ = conditions(m)
		state.append('open' if ok_ else 'standdown' if all('stand-down' in x for x in why_) else 'closed')
	state = np.array(state)
	present = sorted({b['programme'] for b in blocks} | {r['programme'] for r in d.requests if r['programme'] != 'neo' or (r.get('created') or 0) < m1})
	cf_h = (cf_mjd - m0) * 24
	for k in (range(len(times)) if not a.at else [int(round(x * 60 / a.step)) for x in a.at]):
		mjd = times[k]
		i = d.grid.index(mjd)
		fig = plt.figure(figsize=(12.8, 7.2), facecolor=BG)
		# ---- sky map ----
		axs = fig.add_axes([0.01, 0.285, 0.44, 0.70], facecolor=BG)
		axs.set_xlim(-RMAX - 8, RMAX + 8)
		axs.set_ylim(-RMAX - 8, RMAX + 8)
		axs.set_aspect('equal')
		axs.axis('off')
		disc = plt.Circle((0, 0), RMAX, color='#0d2a52', zorder=0)
		axs.add_patch(disc)
		kf = sky.index(mjd_s(mjd))
		if kf is not None:
			op = sky_image(SkyMap(decode_plane(sky.planes[kf]), sky.zmax, sky.t[kf]))
			im = axs.imshow(np.ma.masked_invalid(op), cmap=CLOUD_CMAP, vmin=0, vmax=1, extent=(-RMAX, RMAX, -RMAX, RMAX),
							origin='lower', interpolation='bilinear', zorder=1)
			im.set_clip_path(disc)
		else:   # no camera frame: grey, so it is not read as clear sky
			axs.add_patch(plt.Circle((0, 0), RMAX, color='#3a4250', zorder=1))
			axs.text(0, 0, 'no camera frame', color=TEXT, fontsize=14, ha='center', va='center', zorder=3,
					 bbox=dict(boxstyle='round,pad=0.3', fc=BG, ec='none', alpha=0.7))
		# below the elevation limit: shaded rim
		th = np.linspace(0, 2 * np.pi, 361)
		rl = 90 - tel.min_alt_deg
		rim = np.r_[np.c_[rl * np.cos(th), rl * np.sin(th)], np.c_[RMAX * np.cos(th[::-1]), RMAX * np.sin(th[::-1])]]
		axs.add_patch(plt.Polygon(rim, closed=True, fc='#05080d', alpha=0.6, ec='none', zorder=2))
		rs = 90 - (tel.science_min_alt_deg or tel.min_alt_deg)
		band = np.r_[np.c_[rs * np.cos(th), rs * np.sin(th)], np.c_[rl * np.cos(th[::-1]), rl * np.sin(th[::-1])]]
		axs.add_patch(plt.Polygon(band, closed=True, fc='#05080d', alpha=0.3, ec='none', zorder=2))
		axs.add_patch(plt.Circle((0, 0), rs, fill=False, ec='#8fa3bd', lw=1.0, ls=(0, (4, 3)), zorder=3))
		for alt_r in (30, 60):
			axs.add_patch(plt.Circle((0, 0), 90 - alt_r, fill=False, ec='#8fa3bd', lw=0.7, alpha=0.5, zorder=3))
			x0, y0 = xy(alt_r, 315)
			axs.text(x0, y0, f'{alt_r}°', color=TEXT, fontsize=10, ha='center', va='center', zorder=3,
					 bbox=dict(boxstyle='round,pad=0.15', fc=BG, ec='none', alpha=0.6))
		for lab, az0 in (('N', 0), ('E', 90), ('S', 180), ('W', 270)):
			x0, y0 = xy(90 - RMAX + 2.3, az0)
			axs.text(x0, y0, lab, color=TEXT, fontsize=13, weight='bold', ha='center', va='center', zorder=9)
		# the Moon and its exclusion zone
		ma, mz = d.grid.moon_alt[i], d.grid.moon_az[i]
		if ma > 0:
			zx, zy = zone(ma, mz, tel.min_moon_deg)
			fill_ = plt.Polygon(np.c_[zx, zy], closed=True, fc='#f3d36b', alpha=0.16, ec='none', zorder=3)
			edge_ = plt.Polygon(np.c_[zx, zy], closed=True, fill=False, ec='#f3d36b', lw=2.2, ls=(0, (5, 3)), zorder=4)
			for pz in (fill_, edge_):
				axs.add_patch(pz)
				pz.set_clip_path(disc)
			mx, my = xy(max(ma, 90 - RMAX - 4), mz)
			axs.plot(mx, my, 'o', ms=15, color='#f3d36b', mec=BG, mew=1.5, zorder=8)
			axs.text(mx, my + (6 if my > 0 else -6), 'Moon', color='#f3d36b', fontsize=11, weight='bold', ha='center', va='bottom' if my > 0 else 'top', zorder=8)
		# requests the dispatcher could take now
		done_before = {b['id'] for b in blocks if b['complete'] and b['end_mjd'] <= mjd}
		for j, r in enumerate(d.requests):
			if not d.static[j, i] or r['id'] in done_before or (r.get('created') or -np.inf) > mjd:
				continue
			name, col, mk = PROG[r['programme']]
			x0, y0 = xy(d.alt[j, i], d.az[j, i])
			axs.plot(x0, y0, mk, color=col, ms=(19 if mk == '*' else 9), mec=BG, mew=1.2, zorder=5)
		cur = [b for b in blocks if b['start_mjd'] <= mjd < b['end_mjd']]
		ok, why, w = conditions(mjd)
		if cur:
			b = cur[0]
			j = ids.index(b['id'])
			x0, y0 = xy(d.alt[j, i], d.az[j, i])
			for cid in b.get('covers', []):
				if cid in ids:
					jc = ids.index(cid)
					xc, yc = xy(d.alt[jc, i], d.az[jc, i])
					axs.plot(xc, yc, 'o', ms=16, mfc='none', mec=MOA_COLOUR, mew=2.0, zorder=7)
			axs.plot(x0, y0, 'o', ms=30, mfc='none', mec=BG, mew=7, zorder=6)
			axs.plot(x0, y0, 'o', ms=30, mfc='none', mec=MOA_COLOUR, mew=3.2, zorder=7)
			lab = b['name'].replace('_', ' ')
			if lab.startswith('LSST ') and len(lab) > 14:
				lab = 'LSST …' + lab[-6:]
			right = x0 < 0   # label towards the map's centre line, never past the map edge
			axs.text(x0 + (7 if right else -7), y0 + 7, lab, color=BG, fontsize=12, weight='bold', ha='left' if right else 'right',
					 zorder=9, clip_on=True, bbox=dict(boxstyle='round,pad=0.3', fc=MOA_COLOUR, ec='none'))
		# ---- text panel ----
		tl = pd.Timestamp(Time(mjd, format='mjd').datetime).tz_localize('UTC').tz_convert(NZ)
		fig.text(0.47, 0.925, 'MOA-II dynamic scheduler', color=TEXT, fontsize=22, weight='bold')
		fig.text(0.47, 0.875, f"Replay of the night of {pd.Timestamp(a.night):%-d %B %Y}   {tl:%H:%M} NZDT", color=DIM, fontsize=14)
		if cur:
			name, col, mk = PROG[b['programme']]
			r = d.requests[j]
			e = r['exposures'][0]
			exp_s = e['exptime'] + tel.readout_s
			if mjd < b['first_exp_mjd']:
				prev = [q for q in blocks if q['end_mjd'] <= b['start_mjd'] and q.get('n_exp',0) > 0]
				pf = d.requests[ids.index(max(prev,key=lambda q: q['end_mjd'])['id'])]['exposures'][-1]['filter'] if prev else None
				detail = 'slewing and changing filter' if pf is not None and pf != e['filter'] else 'slewing'
			else:
				detail = f"exposure {min(b['n_planned'], int((mjd - b['first_exp_mjd']) * DAY // exp_s) + 1)} of {b['n_planned']}, {e['filter']} {e['exptime']:g} s"
			more = len(b.get('covers', []))
			head, sub, hcol = f"Observing {b['name'].replace('_', ' ')}", f"{name}: {detail}" + (f"\n+{more} more target{'s' if more > 1 else ''} in the same field" if more else ''), MOA_COLOUR
		elif not ok:
			is_sd = all('stand-down' in x for x in why)
			head = 'Closed: stand-down' if is_sd else 'Closed: weather'
			sub = '; '.join(reason_text(x) for x in why)
			hcol = DOME['standdown'] if is_sd else '#ff7b72'
		else:
			head, sub, hcol = 'Open, waiting', 'no target is clear for its next exposure', DIM
		fig.text(0.47, 0.79, head, color=hcol, fontsize=19, weight='bold')
		fig.text(0.47, 0.765, sub, color=TEXT, fontsize=13, va='top', linespacing=1.4)
		lines = []
		if w is not None:
			lines.append(f"Wind {w.get('wind_speed_kmh', 0):.0f} km/h (closes above {tel.closure.get('wind_speed_kmh')}), gusts {w.get('wind_gust_kmh', 0):.0f}")
			lines.append(f"Humidity {w.get('humidity_pct', 0):.0f} % (closes above {tel.closure.get('humidity_pct')}), " + ('no rain' if not w.get('rain_rate_mm_h') else f"rain {w['rain_rate_mm_h']:.1f} mm/h"))
		lines.append(f"All-sky camera: {100 * cf.cloud_fraction.values[np.argmin(np.abs(cf_mjd - mjd))]:.0f} % of the sky cloudy" if kf is not None else 'All-sky camera: no frame (twilight or missing)')
		fig.text(0.47, 0.685, '\n'.join(lines), color=TEXT, fontsize=13, linespacing=1.55, va='top')
		yk = 0.535
		for key in present:
			name, col, mk = PROG[key]
			fig.lines.append(matplotlib.lines.Line2D([0.478], [yk + 0.012], marker=mk, color=col, ms=(16 if mk == '*' else 10), mec=BG, transform=fig.transFigure))
			fig.text(0.495, yk, name, color=TEXT, fontsize=13)
			yk -= 0.038
		fig.text(0.47, yk + 0.005, 'Gold rings: MOA-II target (small: others in the same field)\nDashed yellow: 60° from the Moon (excluded)\nShaded: below 30° (alerts only), darker below 19.5°',
				 color=DIM, fontsize=11.5, linespacing=1.5, va='top')
		# ---- timeline: MOA-II blocks, dome, camera cloud ----
		axt = fig.add_axes([0.085, 0.055, 0.895, 0.165], facecolor=PANEL)
		hrs = (times - m0) * 24
		for b in blocks:
			name, col, mk = PROG[b['programme']]
			x0, xe, x1 = ((b[kk] - m0) * 24 for kk in ('start_mjd', 'first_exp_mjd', 'end_mjd'))
			axt.broken_barh([(x0, max(xe - x0, 1e-4))], (2.15, 0.7), color=col, alpha=0.45)
			axt.broken_barh([(xe, max(x1 - xe, 1e-4))], (2.15, 0.7), color=col)
		for st_, col in DOME.items():
			m = (state == st_).astype(int)
			for s0, s1 in zip(np.where(np.diff(np.r_[0, m]) == 1)[0], np.where(np.diff(np.r_[m, 0]) == -1)[0]):
				axt.broken_barh([(hrs[s0], hrs[s1] - hrs[s0] + a.step / 3600)], (1.15, 0.7), color=col)
		axt.fill_between(cf_h, 0.1, 0.1 + 0.8 * cf.cloud_fraction.values, color='#c4ceda', alpha=0.8, lw=0)
		axt.axvline((mjd - m0) * 24, color=TEXT, lw=2)
		axt.set_xlim(0, hrs[-1] + a.step / 3600)
		axt.set_ylim(0, 3)
		axt.set_yticks([0.5, 1.5, 2.5])
		axt.set_yticklabels(['Cloud', 'Dome', 'MOA-II'], color=TEXT, fontsize=12)
		h0 = pd.Timestamp(Time(m0, format='mjd').datetime).tz_localize('UTC').tz_convert(NZ)
		first = (60 - h0.minute) / 60.0
		ticks = np.arange(first, hrs[-1] + 0.01, 1.0)
		axt.set_xticks(ticks)
		axt.set_xticklabels([f"{(h0 + pd.Timedelta(hours=t_)):%H:00}" for t_ in ticks], color=TEXT, fontsize=11)
		axt.tick_params(length=0)
		for sp in axt.spines.values():
			sp.set_visible(False)
		x = 0.085
		for lab, col in (('open', DOME['open']), ('stand-down', DOME['standdown']), ('closed (weather)', DOME['closed'])):
			fig.patches.append(Rectangle((x, 0.232), 0.012, 0.018, color=col, transform=fig.transFigure, figure=fig))
			fig.text(x + 0.016, 0.233, lab, color=DIM, fontsize=11)
			x += 0.03 + 0.0075 * len(lab)
		fig.text(x + 0.01, 0.233, 'MOA-II bars: pale = slew (and filter change if any), solid = exposures', color=DIM, fontsize=11)
		fig.savefig(os.path.join(tmp, f'f{k:04d}.png'), dpi=100, facecolor=fig.get_facecolor())
		plt.close(fig)
	if a.at:
		for k in sorted(os.listdir(tmp)):
			shutil.copy(os.path.join(tmp, k), a.out.replace('.mp4', f'_{k}'))
		shutil.rmtree(tmp)
		print('previews written')
		return
	if a.no_encode:
		print('frames in', tmp, n, 'frames')
		return
	subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-framerate', str(a.fps), '-i', os.path.join(tmp, 'f%04d.png'), '-c:v', 'libx264',
					'-pix_fmt', 'yuv420p', '-vf', 'pad=ceil(iw/2)*2:ceil(ih/2)*2', a.out], check=True)
	shutil.rmtree(tmp)
	print(a.out, n, 'frames')


if __name__ == '__main__':
	main()
