"""
Compares two month replays of replay_moa.py (for example fixed 300 s exposures against exposures from the S/N model)
and writes the observing queue of each night with the new requests' exposures.

For each night and scheduler (dynamic, fixed plan, original): requests completed and good exposures per programme,
good open-shutter hours, the fraction of block time with the shutter open on good exposures, distinct targets with a
good exposure, and the response time of the targets of opportunity. The queue of the dynamic scheduler in the new run
is listed block by block (UT start and end, programme, target, filter, exposure, count, good exposures, predicted and
target S/N) from the requests rebuilt as replay_moa.py builds them.
Writes <out>/compare_nights.csv, <out>/compare_month.csv, <out>/queue_<night>.csv and <out>/compare_month.png.
Run (whetu, MJO_FEEDS and PYTHONPATH as for replay_moa.py): python compare_replays.py --old <dir> --new <dir> --out <dir>
"""
import argparse
import glob
import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from astropy.time import Time

PROGRAMMES = ('look','fink','neo','lsst_shadow')
SCHEDULERS = ('dynamic','fixed','original')
DAY = 86400.0


def style():
	plt.rc('font',family='serif',size=9)
	plt.rc('mathtext',fontset='cm')
	plt.rc('axes',labelsize=12,titlesize=10)
	plt.rc('xtick',labelsize=9)
	plt.rc('ytick',labelsize=9)
	plt.rc('legend',fontsize=9,edgecolor='white')
	plt.rcParams['figure.constrained_layout.use'] = True


def night_rows(path,label):
	d = json.load(open(path))
	out = []
	for sch, blocks in d['blocks'].items():
		b = pd.DataFrame(blocks)
		row = {'night': d['night'],'run': label,'scheduler': sch,'n_requests': d['n_requests'],'blocks': len(b)}
		if len(b):
			dur = (b.end_mjd - b.start_mjd).clip(lower=0) * DAY
			row['block_h'] = float(dur.sum() / 3600)
			row['good_open_h'] = float(np.nansum(b.good_open_s) / 3600)
			row['open_fraction'] = row['good_open_h'] / row['block_h'] if row['block_h'] > 0 else np.nan
			row['targets_observed'] = int(b[b.n_good > 0].id.nunique())
			for p in PROGRAMMES:
				s = b[b.programme == p]
				row[f'{p}_complete'] = int(s[s.complete].id.nunique()) if len(s) else 0
				row[f'{p}_good_exp'] = int(s.n_good.sum()) if len(s) else 0
			too = b[b.programme == 'neo']
			if len(too):
				resp = [(s.first_exp_mjd.min() - s.created_mjd.iloc[0]) * DAY / 60 for _, s in too.groupby('id')]
				row['too_observed'] = len(resp)
				row['too_response_median_min'] = float(np.median(resp))
		out.append(row)
	return out


def queue(path,out_dir):
	"""The dynamic scheduler's blocks of the night with the exposures of the rebuilt requests."""
	from replay_inputs import night_requests
	from replay_moa import inject
	from otehiwai_po.dispatch import Dispatcher
	d = json.load(open(path))
	night = d['night']
	tel, cfg, m0, m1, reqs = night_requests(night)
	reqs = reqs + inject(Dispatcher(tel,reqs,m0,m1,cfg),tel,cfg,m0,m1,int(night.replace('-','')))
	by_id = {r['id']: r for r in reqs}
	rows = []
	for b in d['blocks'].get('dynamic',[]):
		r = by_id.get(b['id'],{})
		e = (r.get('exposures') or [{}])[0]
		rows.append({'start_ut': Time(b['start_mjd'],format='mjd').iso[11:19],'end_ut': Time(b['end_mjd'],format='mjd').iso[11:19],
			'programme': b['programme'],'target': b['name'],'magnitude': r.get('magnitude'),'filter': e.get('filter'),
			'exptime_s': e.get('exptime'),'n_exp': b['n_exp'],'n_good': b['n_good'],'good_open_s': b['good_open_s'],
			'snr_predicted': e.get('snr'),'snr_target': e.get('snr_target'),'basis': e.get('basis'),'cap': e.get('limit'),
			'complete': b['complete']})
	q = pd.DataFrame(rows)
	q.to_csv(os.path.join(out_dir,f'queue_{night}.csv'),index=False)
	return q


def main():
	ap = argparse.ArgumentParser()
	ap.add_argument('--old',required=True)
	ap.add_argument('--new',required=True)
	ap.add_argument('--out',required=True)
	ap.add_argument('--old_label',default='fixed 300 s')
	ap.add_argument('--new_label',default='S/N model')
	a = ap.parse_args()
	os.makedirs(a.out,exist_ok=True)
	rows = []
	for label, d in ((a.old_label,a.old),(a.new_label,a.new)):
		for p in sorted(glob.glob(os.path.join(d,'20??-??-??.json'))):
			rows += night_rows(p,label)
	n = pd.DataFrame(rows)
	common = set(n[n.run == a.old_label].night) & set(n[n.run == a.new_label].night)
	n = n[n.night.isin(common)]
	n.to_csv(os.path.join(a.out,'compare_nights.csv'),index=False)
	cols = ['good_open_h','block_h','targets_observed'] + [f'{p}_complete' for p in PROGRAMMES] + [f'{p}_good_exp' for p in PROGRAMMES] + ['too_observed']
	m = n.groupby(['scheduler','run'])[cols].sum()
	m['open_fraction'] = m.good_open_h / m.block_h
	m['too_response_median_min'] = n.groupby(['scheduler','run']).too_response_median_min.median()
	m.to_csv(os.path.join(a.out,'compare_month.csv'))
	pd.set_option('display.width',250)
	print(f'{len(common)} nights in both runs')
	print(m.round(2).to_string())
	for p in sorted(glob.glob(os.path.join(a.new,'20??-??-??.json'))):
		if json.load(open(p))['night'] in common:
			queue(p,a.out)
	style()
	fw = 240.0 / 72.27
	fig, ax = plt.subplots(1,3,figsize=(3 * fw,1.0 * fw))
	x = np.arange(len(SCHEDULERS))
	for k, (metric, title, lab) in enumerate((('targets_observed','Distinct targets with a good exposure','Targets'),
											 ('good_open_h','Good open-shutter time','Hours'),
											 ('open_fraction','Shutter open on good exposures within blocks','Fraction'))):
		for j, (run, col) in enumerate(((a.old_label,'0.55'),(a.new_label,'royalblue'))):
			v = [m.loc[(s,run),metric] if (s,run) in m.index else np.nan for s in SCHEDULERS]
			ax[k].bar(x + (j - 0.5) * 0.38,v,0.36,color=col,label=run.capitalize())
		ax[k].set_xticks(x); ax[k].set_xticklabels([s.capitalize() for s in SCHEDULERS])
		ax[k].set_ylabel(lab); ax[k].set_title(title)
	ax[0].legend()
	fig.suptitle(f'MOA replays of {len(common)} November 2026 nights: {a.old_label} against exposures from the {a.new_label}',fontsize=10)
	fig.savefig(os.path.join(a.out,'compare_month.png'),dpi=200,bbox_inches='tight')


if __name__ == '__main__':
	main()
