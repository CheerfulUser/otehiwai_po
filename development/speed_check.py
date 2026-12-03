"""
Compute time of the dynamic dispatcher against the original scheduler (astroplan PriorityScheduler with
SchedulerMTJOHN's MOA set-up) on the same MOA requests for one night. Run: python speed_check.py 2026-11-20
"""
import sys
import time
import numpy as np
from replay_inputs import night_requests
from otehiwai_po.dispatch import Dispatcher
from otehiwai_po.conditions import Conditions

date = sys.argv[1] if len(sys.argv) > 1 else '2026-11-20'
tel, cfg, m0, m1, reqs = night_requests(date)
by = {}
for r in reqs:
	by[r['programme']] = by.get(r['programme'],0) + 1
print(date,len(reqs),'requests',by)
t = time.perf_counter()
d = Dispatcher(tel,reqs,m0,m1,cfg)
t_build = time.perf_counter() - t
t = time.perf_counter()
n = 200
for k in range(n):
	d.decide(m0 + (m1 - m0) * k / n,Conditions())
t_dec = (time.perf_counter() - t) / n
t = time.perf_counter()
q = d.project(m0)
t_proj = time.perf_counter() - t
print(f'dispatcher: visibility {t_build:.2f} s, one decision {1e3 * t_dec:.2f} ms, whole-night projection {t_proj:.2f} s ({len(q)} blocks)')

# original scheduler on the same requests
sys.path.insert(0,str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'otehiwai_po'))
import warnings
warnings.filterwarnings('ignore')
from astroplan import Observer, ObservingBlock, FixedTarget
from astroplan.constraints import AtNightConstraint, AirmassConstraint, MoonSeparationConstraint, AltitudeConstraint
from astroplan.scheduling import PriorityScheduler, Schedule
from astropy.time import Time
from astropy.coordinates import SkyCoord
import astropy.units as u
from SchedulerMTJOHN import MOA_transitioner
blocks = []
for r in reqs:
	tg = FixedTarget(SkyCoord(r['ra'] * u.deg,r['dec'] * u.deg),name=r['name'])
	for e in r['exposures']:
		blocks.append(ObservingBlock.from_exposures(tg,max(r['priority'],1),e['exptime'] * u.s,e['count'],tel.readout_s * u.s,configuration={'filter': e['filter']}))
cons = [AirmassConstraint(max=2.5,boolean_constraint=False),AtNightConstraint.twilight_civil(),MoonSeparationConstraint(min=30 * u.deg),AltitudeConstraint(min=tel.min_alt_deg * u.deg)]
obs = Observer(location=tel.location)
t = time.perf_counter()
s = Schedule(Time(m0,format='mjd'),Time(m1,format='mjd'))
PriorityScheduler(constraints=cons,observer=obs,transitioner=MOA_transitioner(),time_resolution=60 * u.s)(blocks,s)
t_old = time.perf_counter() - t
nb = sum(1 for sl in s.slots if hasattr(sl.block,'target'))
print(f'original PriorityScheduler: {t_old:.1f} s for one fixed plan ({nb} blocks scheduled of {len(blocks)})')
