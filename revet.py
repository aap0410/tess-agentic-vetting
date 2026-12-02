"""Re-run analyse() on already flagged candidates with the v2 vetting rules."""
import json, glob, sys
sys.path.insert(0, '.')
import tess_search as ts
known = ts.known_tics()
rows = [json.loads(l) for f in glob.glob('results/sector_*_QLP.jsonl') for l in open(f) if l.strip()]
c = [r for r in rows if r.get('candidate')]
uris = {}
from astroquery.mast import Observations
for r in c:
    prods = Observations.get_product_list(Observations.query_criteria(obs_id=r['obs_id']))
    u = [str(x) for x in prods['dataURI'] if str(x).endswith('.fits')]
    r2 = ts.analyse(u[0], r['obs_id'], known)
    print(r['tic'], round(r2['period'],3), 'sin_ratio', round(r2['sin_amp_ratio'],2), 'edge', r2['edge_period'], 'CAND' if r2['candidate'] else 'rejected', flush=True)
