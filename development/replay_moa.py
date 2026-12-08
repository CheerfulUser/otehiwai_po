"""
Replays MOA nights with the recorded all-sky cloud and weather, comparing the dynamic dispatcher with a fixed plan
made at the start of the night (the dispatcher's projection) and the original scheduler (astroplan PriorityScheduler
with the MOA set-up), on the same requests: LOOK comets and Fink alerts from the cached lists (replay_inputs.py),
plus N_TOO synthetic NEOCP-like targets of opportunity per night (seeded by the night) arriving at random times on
targets observable for at least an hour (programme 'neo' settings: R, exposures from the detector model at the
programme's target S/N on a synthetic V drawn uniformly over TOO_MAG, within the trailing limit at TOO_RATE, filling
block_s; the V draws use their own generator so positions and arrival times match earlier replays). Every exposure is judged against the recorded conditions (otehiwai_po.replay).
Writes <out>/<night>.json (all blocks of each scheduler) and <out>/summary.csv.
Run: python replay_moa.py --archive <allskycloud out dir> --history <site monitor history> --out <dir> NIGHT [NIGHT ...]
"""
import argparse
import json
import os
import time
import numpy as np
import pandas as pd
from replay_inputs import night_requests
from otehiwai_po.dispatch import Dispatcher, DAY
from otehiwai_po.history import History
from otehiwai_po.request import make_request
from otehiwai_po.exptime import exposures
from otehiwai_po.replay import ArchiveSky, WeatherRecord, Truth, run_dynamic, run_plan, projection_plan, astroplan_plan
from astropy.time import Time

N_TOO = 3
TOO_RATE = 10.0     # "/min, a typical fast NEOCP candidate (synthetic)
TOO_MAG = (18.0,21.0)   # V of the synthetic candidates, up to the programme's max_mag 21
LEGACY = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),'otehiwai_po')


def inject(d,tel,cfg,m0,m1,seed):
	"""
	Synthetic targets of opportunity: arrival uniform from 30 min after the night starts to 90 min before it ends; the
	target a random grid direction observable (static limits) for the hour after arrival.
	"""
	rng = np.random.default_rng(seed)
	rmag = np.random.default_rng(seed + 1)
	c = cfg['programmes']['neo']
	g = d.grid
	ra_try, dec_try = rng.uniform(0,360,400), np.degrees(np.arcsin(rng.uniform(-1,np.sin(np.radians(20)),400)))
	from otehiwai_po.observatory import precess
	pr, pdd = precess(ra_try,dec_try,g.mid)
	alt, _ = g.altaz(pr,pdd)
	out = []
	for k in range(N_TOO):
		tc = rng.uniform(m0 + 0.5 / 24,m1 - 1.5 / 24)
		i = g.index(tc)
		j1 = min(len(g.mjd),i + int(3600 / g.step_s))
		ok = np.where((alt[:,i:j1] >= max(tel.min_alt_deg,30)).all(axis=1) & (g.sun_alt[i] <= tel.sun_max_alt_deg))[0]
		if not len(ok):
			continue
		q = int(rng.choice(ok))
		v = float(rmag.uniform(*TOO_MAG))
		exps = exposures(tel,[c['filter']],v,c['snr'],block_s=c['block_s'],rate=TOO_RATE)
		out.append(make_request('neo',f'TOO{k + 1}',exps,0,ra=ra_try[q],dec=dec_try[q],too=True,rate=TOO_RATE,magnitude=v,
								created=tc,windows=[[tc,m1]],source='synthetic'))
	return out


def summary(night,name,blocks,reqs,secs):
	b = pd.DataFrame(blocks)
	row = {'night': night,'scheduler': name,'compute_s': secs,'blocks': len(b),'too_injected': sum(1 for r in reqs if r['programme'] == 'neo')}
	if not len(b):
		return row
	for p in ('look','fink','neo','lsst_shadow'):
		s = b[b.programme == p]
		row[f'{p}_complete'] = int(s[s.complete].id.nunique())   # requests with every exposure in (over one or more blocks)
		row[f'{p}_good_exp'] = int(s.n_good.sum())
		row[f'{p}_bad_exp'] = int((s.n_exp - s.n_good).sum())
		row[f'{p}_good_open_h'] = float(np.nansum(s.good_open_s) / 3600)
	row['unknown_exp'] = int(b.n_unknown.sum())
	too = b[b.programme == 'neo']
	if len(too):
		first = [(s.first_exp_mjd.min() - s.created_mjd.iloc[0]) * DAY / 60 for _, s in too.groupby('id')]
		row['too_response_min'] = ';'.join(f'{v:.1f}' for v in first)
	return row


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--archive',required=True)
	ap.add_argument('--history',required=True)
	ap.add_argument('--out',required=True)
	ap.add_argument('--dynamic_only',action='store_true')
	ap.add_argument('--visits',help='visit history (JSON lines) carried from night to night for the dynamic scheduler; nights are run in the order given')
	ap.add_argument('--forecast_gate',help="override dispatch forecast_gate ('exposure+readout', 'exposure', 'none')")
	ap.add_argument('nights',nargs='+')
	a = ap.parse_args()
	os.makedirs(a.out,exist_ok=True)
	rows = []
	for night in a.nights:
		nd = os.path.join(a.archive,night)
		if not os.path.exists(os.path.join(nd,'opacity.npz')):
			print(night,'no archive night',flush=True)
			continue
		tel, cfg, m0, m1, reqs = night_requests(night)
		if a.forecast_gate:
			cfg['dispatch']['forecast_gate'] = a.forecast_gate
		dates = sorted({Time(m,format='mjd').iso[:10] for m in (m0 - 0.05,m1)})
		sky = ArchiveSky(nd,cfg['dispatch']['sky_max_age_s'],cfg['dispatch']['sky_history'],cfg['clear_opacity'])
		truth = Truth(sky,WeatherRecord(a.history,[Time(m0 - 1,format='mjd').iso[:10]] + dates,cfg['dispatch']['weather_max_age_s']),tel.closure,cfg['clear_opacity'],{'rain': cfg.get('rain_standdown_s',0),'wind': cfg.get('wind_standdown_s',0)})
		d0 = Dispatcher(tel,reqs,m0,m1,cfg)
		reqs = reqs + inject(d0,tel,cfg,m0,m1,int(night.replace('-','')))
		res = {}
		d = Dispatcher(tel,reqs,m0,m1,cfg,history=History(a.visits) if a.visits else None)
		t = time.perf_counter()
		res['dynamic'] = run_dynamic(d,truth,m0,m1)
		rows.append(summary(night,'dynamic',res['dynamic'],reqs,time.perf_counter() - t))
		if a.dynamic_only:
			json.dump({'night': night,'night_mjd': [m0,m1],'n_requests': len(reqs),'blocks': res},open(os.path.join(a.out,f'{night}.json'),'w'),default=float)
			pd.DataFrame(rows).to_csv(os.path.join(a.out,f'summary_{a.nights[0]}.csv'),index=False)
			print(night,rows[-1],flush=True)
			continue
		d = Dispatcher(tel,reqs,m0,m1,cfg)
		t = time.perf_counter()
		plan = projection_plan(d,m0)
		ts = time.perf_counter() - t
		res['fixed'] = run_plan(d,plan,truth,m1)
		rows.append(summary(night,'fixed',res['fixed'],reqs,ts))
		d = Dispatcher(tel,reqs,m0,m1,cfg)
		plan, ts = astroplan_plan(d,m0,m1,LEGACY)
		res['original'] = run_plan(d,plan,truth,m1)
		rows.append(summary(night,'original',res['original'],reqs,ts))
		json.dump({'night': night,'night_mjd': [m0,m1],'n_requests': len(reqs),'blocks': res},open(os.path.join(a.out,f'{night}.json'),'w'),default=float)
		print(night,{r['scheduler']: (r.get('look_complete'),r.get('fink_complete'),r.get('neo_complete'),r.get('too_response_min')) for r in rows[-3:]},flush=True)
		pd.DataFrame(rows).to_csv(os.path.join(a.out,f'summary_{a.nights[0]}.csv'),index=False)


if __name__ == '__main__':
	main()
