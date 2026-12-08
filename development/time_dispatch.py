"""
Computing time of the dynamic scheduler on one archived night, step by step.

Initial schedule: loading the night's requests, building the Dispatcher (visibility of every request on the night
grid) and projecting the whole night with clear sky (Dispatcher.project). Updates, at N_SAMPLES times through the
night: building the conditions from the newest all-sky frame with its cloud forecast (the replay's Truth with the
frame cache cleared, so every sample is a new frame), a decision while idle, a decision during a block (the check
before every exposure) and the projection of the rest of the night. Prints medians and ranges.
Run (whetu, as replay_moa.py): python time_dispatch.py --archive <out dir> --history <history dir> NIGHT [--samples 20]
"""
import argparse
import os
import time
import numpy as np
from astropy.time import Time
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.replay import ArchiveSky, WeatherRecord, Truth
from replay_inputs import night_requests
from replay_moa import inject


def clock(f,*a,**k):
	t = time.perf_counter()
	r = f(*a,**k)
	return r, time.perf_counter() - t


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--archive',required=True)
	ap.add_argument('--history',required=True)
	ap.add_argument('--samples',type=int,default=20)
	ap.add_argument('night')
	a = ap.parse_args()
	(tel, cfg, m0, m1, reqs), t_load = clock(night_requests,a.night)
	d0 = Dispatcher(tel,reqs,m0,m1,cfg)
	reqs = reqs + inject(d0,tel,cfg,m0,m1,int(a.night.replace('-','')))
	d, t_init = clock(Dispatcher,tel,reqs,m0,m1,cfg)
	plan, t_plan = clock(d.project,m0)
	print(f'{a.night}: {len(reqs)} requests, night {Time(m0,format="mjd").iso[11:16]}-{Time(m1,format="mjd").iso[11:16]} UT, grid step {d.step_s:.0f} s')
	print(f'initial schedule: load requests {t_load:.2f} s, build dispatcher {t_init:.2f} s, project the night (clear sky) {t_plan:.2f} s '
		  f'({len(plan)} blocks); total {t_load + t_init + t_plan:.2f} s')
	dates = sorted({Time(m,format='mjd').iso[:10] for m in (m0 - 0.05,m1)})
	sky = ArchiveSky(os.path.join(a.archive,a.night),cfg['dispatch']['sky_max_age_s'],cfg['dispatch']['sky_history'],cfg['clear_opacity'])
	truth = Truth(sky,WeatherRecord(a.history,[Time(m0 - 1,format='mjd').iso[:10]] + dates,cfg['dispatch']['weather_max_age_s']),tel.closure,cfg['clear_opacity'])
	rows = []
	for t in np.linspace(m0 + 0.02,m1 - 0.02,a.samples):
		sky._sky = {}
		cond, t_cond = clock(truth.conditions,t)
		dec, t_idle = clock(d.decide,t,cond)
		# the per-exposure check needs a running block: the decision's block, or the best block under clear sky
		blk = dec if dec['action'] == 'start' else d.decide(t,type(cond)(True,[],None,None,cond.utc_s)) if cond is not None else None
		t_run = clock(d.decide,t,cond,blk)[1] if blk is not None and blk.get('action') == 'start' else np.nan
		_, t_proj = clock(d.project,t)
		rows.append((t_cond,t_idle,t_run,t_proj,cond.open,cond.sky is not None))
	r = np.array([x[:4] for x in rows],dtype=float)
	for k, name in enumerate(('conditions from a new all-sky frame (with cloud forecast)','decision while idle','decision during a block (per exposure)','re-project the rest of the night')):
		print(f'update: {name}: median {np.nanmedian(r[:,k]):.3f} s, range {np.nanmin(r[:,k]):.3f}-{np.nanmax(r[:,k]):.3f} s')
	tot = np.nansum(r,axis=1)
	print(f'update total (new frame, decision, re-projection): median {np.median(tot):.2f} s, max {tot.max():.2f} s; '
		  f'{sum(x[5] for x in rows)} of {len(rows)} samples had a camera frame, {sum(x[4] for x in rows)} open')


if __name__ == '__main__':
	main()
