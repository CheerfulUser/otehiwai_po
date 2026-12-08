"""
LSST shadow survey with MOA: one pointing on each LSST Deep Drilling Field, revisited every cadence_s while observable
(requirements doc science cases: shadows the LSST fields and fills any available time).
"""
from ..request import make_request
from ..exptime import exposures, bands_for


def requests(telescope,cfg):
	return [make_request('lsst_shadow',name,exposures(telescope,bands_for(cfg,telescope),None,cfg['snr'],count=cfg['count'],depth_mag=cfg['depth_mag']),cfg['priority'],
						 ra=ra,dec=dec,visits=cfg['visits'],cadence_s=cfg['cadence_s'],source='LSST DDF') for name, ra, dec in cfg['ddf']]
