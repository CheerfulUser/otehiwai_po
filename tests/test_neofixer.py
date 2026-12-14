import pytest
from otehiwai_po.observatory import Telescope, load_config
from otehiwai_po.sources import neofixer

MOA, BC = Telescope('moa'), Telescope('bc')
CFG = dict(load_config('programmes.json')['programmes']['neofixer'],unc_factor=1.0)
M0, M1 = 61388.40, 61388.64
NOW = M0 + 0.05


def target(name='2026 AA',packed='K26A00A',**kw):
	return dict({'packed': packed,'provisional': name,'number': None,'score': 5.0,'priority': 'medium','vmag': 19.0,'neocp': False,'neo': 100,
				 'geo': 0,'comet': None,'residual': 0.7,'obs last': 1.0,'obs num': 30,'arc len': 5.0,'h': 24.0,'moid': 0.01},**kw)


def eph(unc=0.1,V=19.0,rate=5.0,start=M0 - 0.1,fetched=NOW):
	t = [start + k / 96 for k in range(60)]
	return {'mjd': t,'ra': [80.0] * 60,'dec': [-40.0 + rate * (x - t[0]) * 1440 / 3600 for x in t],'V': [V] * 60,'unc': [unc] * 60,'fetched_mjd': fetched}


def run(monkeypatch,tel,targets,ephs=None,list_mjd=NOW,default=None):
	def cached(d,name,poll,fetch):
		if name == 'neofixer_474':
			return {'mjd': list_mjd,'targets': targets}
		return (ephs or {}).get(bytes.fromhex(name.split('_')[-1]).decode(),default or eph())
	monkeypatch.setattr(neofixer,'cached',cached)
	return neofixer.requests(tel,CFG,'',M0,M1,NOW)


def test_request_follows_the_ephemeris_and_never_interrupts(monkeypatch):
	r, = run(monkeypatch,BC,[target(vmag=20.5)],default=eph(V=18.5))
	assert r['id'] == 'neofixer:2026 AA' and not r['too'] and r['priority'] > 0
	assert r['magnitude'] == 18.5   # at the time, not the list's
	assert 'track' in r and 'ra' not in r and r['rate'] == pytest.approx(5.0)
	assert r['windows'] == [[NOW,M1]]


@pytest.mark.parametrize('change',[{'neocp': True},{'neocp': None},{'geo': 100},{'neo': 40},{'comet': 1},{'residual': 6.6},{'residual': None},
								   {'score': 1.0},{'score': None},{'vmag': 22.0}])
def test_doubtful_targets_are_left_out(monkeypatch,change):
	assert run(monkeypatch,MOA,[target(**change)]) == []


def test_error_region_must_fit_the_detector(monkeypatch):
	names = lambda tel, unc: [r['name'] for r in run(monkeypatch,tel,[target()],default=eph(unc=unc))]
	assert names(BC,3.0) == ['2026 AA'] and names(MOA,3.0) == ['2026 AA']   # 9'
	assert names(BC,5.0) == [] and names(MOA,5.0) == ['2026 AA']             # 15'
	assert names(MOA,20.0) == []
	monkeypatch.setitem(CFG,'unc_factor',4.0)
	assert names(BC,3.0) == [] and names(MOA,3.0) == ['2026 AA']             # 36'


def test_not_offered_where_the_signal_is_not_reached(monkeypatch):
	assert run(monkeypatch,BC,[target()],default=eph(V=20.95)) == []
	assert len(run(monkeypatch,MOA,[target()],default=eph(V=20.95))) == 1
	assert run(monkeypatch,MOA,[target()],default=eph(V=21.5)) == []   # fainter now than listed


def test_old_or_short_data_are_not_used(monkeypatch):
	assert run(monkeypatch,MOA,[target()],list_mjd=NOW - 0.2) == []
	assert run(monkeypatch,MOA,[target()],default=eph(fetched=NOW - 0.2)) == []
	assert run(monkeypatch,MOA,[target()],default=eph(start=NOW + 0.01)) == []   # begins after now
	assert run(monkeypatch,MOA,[target()],default=eph(start=M0 - 0.5)) == []     # ends before the night does


def test_best_objects_only(monkeypatch):
	ts = [target(f'2026 A{k}',f'K26A0{k:02d}',score=4.0 + k / 100) for k in range(20)]
	r = run(monkeypatch,MOA,ts)
	assert len(r) == CFG['max_targets'] and r[0]['name'] == '2026 A19'


def test_one_failed_fetch_does_not_retry_for_every_object(monkeypatch,tmp_path):
	calls = []
	monkeypatch.setattr(neofixer,'fetch_targets',lambda site, cfg: {'mjd': NOW,'targets': [target(f'2026 A{k}',f'K26A0{k}') for k in range(5)]})
	def fail(site,packed):
		calls.append(packed)
		raise TimeoutError
	monkeypatch.setattr(neofixer,'fetch_ephemeris',fail)
	assert neofixer.requests(MOA,CFG,str(tmp_path),M0,M1,NOW) == [] and len(calls) == 1


def test_ephemeris_for_another_site_or_object_is_refused(monkeypatch):
	monkeypatch.setattr(neofixer,'get_json',lambda url, timeout: {'result': {'obscode': '500','packed': 'K26A00A','entries': []}})
	with pytest.raises(ValueError):
		neofixer.fetch_ephemeris('474','K26A00A')
