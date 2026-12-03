"""
LSST shadow survey with MOA: one pointing on each LSST Deep Drilling Field, revisited every cadence_s while observable
(requirements doc science cases: shadows the LSST fields and fills any available time).
"""
from ..request import make_request


def requests(telescope,cfg):
	return [make_request('lsst_shadow',name,[{'filter': cfg['filter'],'exptime': cfg['exptime_s'] or telescope.exptime_s,'count': cfg['count']}],cfg['priority'],
						 ra=ra,dec=dec,visits=cfg['visits'],cadence_s=cfg['cadence_s'],source='LSST DDF') for name, ra, dec in cfg['ddf']]
