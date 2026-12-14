"""
Links from a request to the public pages of its source, for observers who want more on a target: the MPC NEOCP and
JPL Scout pages of an NEOCP object, JPL's small-body database for a LOOK comet or asteroid, the Fink LSST portal page
of an alert, Rubin's description of the deep-drilling fields for the LSST shadow, and the LOOK target list.
"""
from urllib.parse import quote


def links(r):
	"""[{'label', 'url'}] for request r (none for manual requests)."""
	p, name = r['programme'], str(r['name']).replace(' (revisit)','')
	if p == 'neo':
		return [{'label': 'MPC NEOCP','url': f'https://cgi.minorplanetcenter.net/cgi-bin/showobsorbs.cgi?Obj={quote(name)}&obs=y'},
				{'label': 'JPL Scout','url': f'https://cneos.jpl.nasa.gov/scout/#/object/{quote(name)}'}]
	if p == 'neofixer':
		return [{'label': 'JPL small-body database','url': f'https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr={quote(name)}'},
				{'label': 'NEOfixer','url': 'https://neofixer.arizona.edu/'}]
	if p == 'look':
		return [{'label': 'JPL small-body database','url': f'https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr={quote(name)}'},
				{'label': 'LOOK targets','url': 'https://neoexchange.lco.global/lookproject/'}]
	if p == 'fink' and name.startswith('LSST '):
		return [{'label': 'Fink','url': f'https://lsst.fink-portal.org/{quote(name[5:])}'}]
	if p == 'lsst_shadow':
		return [{'label': 'Rubin deep-drilling fields','url': 'https://survey-strategy.lsst.io/baseline/ddf.html'}]
	return []
