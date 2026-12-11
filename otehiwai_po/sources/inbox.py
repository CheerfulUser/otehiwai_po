"""
Inbox: request files (JSON, one request or a list, in the request.make_request layout) dropped into a folder by any
other system (an ATel or LOOK Slack reader, a Fink stream client, an observer). Files stay until every request in
them has passed its last window, then move to inbox/done.
"""
import glob
import json
import os
import shutil
from ..request import check


def requests(inbox,now_mjd=None,telescope=None,viewer_dir=None,night_mjd0=None,night_mjd1=None):
	out = []
	if not inbox or not os.path.isdir(inbox):
		return out
	for p in sorted(glob.glob(os.path.join(inbox,'*.json'))):
		try:
			d = json.load(open(p))
			raw_list = d if isinstance(d,list) else [d]
			rs = []
			for r in raw_list:
				if r.get('norad_id') and 'ra' not in r and 'track' not in r and telescope is not None and night_mjd0 is not None:
					from . import satellites
					scfg = dict(r,targets=[int(r['norad_id'])],priority=r.get('priority',0),too=r.get('too',True))
					built = satellites.requests(telescope,scfg,viewer_dir,night_mjd0,night_mjd1,now_mjd)
					for b in built:
						prog = r.get('programme','inbox')
						rs.append(check(dict(b,programme=prog,id=f"{prog}:{b['name']}")))
				else:
					rs.append(check(dict(r,programme=r.get('programme','inbox'),id=r.get('id',f"inbox:{r.get('name')}"))))
		except (ValueError,KeyError) as e:
			print(f'inbox: {os.path.basename(p)} skipped ({e})',flush=True)
			continue
		if not rs:
			continue
		ends = [max(b for _, b in r['windows']) for r in rs if r.get('windows')]
		if now_mjd is not None and ends and len(ends) == len(rs) and max(ends) < now_mjd:
			os.makedirs(os.path.join(inbox,'done'),exist_ok=True)
			shutil.move(p,os.path.join(inbox,'done',os.path.basename(p)))
			continue
		out += rs
	return out
