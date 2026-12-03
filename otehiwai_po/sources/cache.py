"""
Cached downloads: a source is fetched again only when its cached copy is older than the programme's poll_s, so
external services are not queried faster than they update.
"""
import json
import os
import time
import urllib.request

USER_AGENT = 'otehiwai_po-scheduler/0.2'


def cached(cache_dir,name,poll_s,fetch):
	"""
	The cached JSON object 'name' if younger than poll_s, otherwise fetch() saved and returned. On a failed fetch the
	old copy is returned if there is one.
	"""
	os.makedirs(cache_dir,exist_ok=True)
	p = os.path.join(cache_dir,name + '.json')
	if os.path.exists(p) and time.time() - os.path.getmtime(p) < poll_s:
		return json.load(open(p))
	try:
		obj = fetch()
	except Exception as e:
		if os.path.exists(p):
			print(f'{name}: fetch failed ({e}); using the cached copy',flush=True)
			return json.load(open(p))
		raise
	tmp = p + '.tmp'
	json.dump(obj,open(tmp,'w'))
	os.replace(tmp,p)
	return obj


def get_json(url,data=None,timeout=60):
	"""
	GET (or POST of a JSON body) and decode JSON.
	"""
	body = json.dumps(data).encode() if data is not None else None
	headers = {'User-Agent': USER_AGENT}
	if body is not None:
		headers['Content-Type'] = 'application/json'
	req = urllib.request.Request(url,data=body,headers=headers)
	return json.loads(urllib.request.urlopen(req,timeout=timeout).read())
