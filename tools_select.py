"""Pick ~20 WALLABY galaxies for the PoC: flag 0, fields inside DECaLS DR10 south, spanning HI size and flux."""
import json, sys
import numpy as np
cat = json.load(open(sys.argv[1]))['galaxies']
fields = {'Hydra', 'NGC 4636', 'NGC 5044', 'NGC 4808'}
g = [x for x in cat if x['flag'] == 0 and any(x['field'].startswith(f) for f in fields)]
print(len(g), 'candidates', sorted({x['field'] for x in g}))
seen, out = set(), []
g.sort(key=lambda x: x['ellMaj'])
# 5 size quintiles x 2 flux halves x 2 = 20, deterministic picks
q = np.array_split(np.arange(len(g)), 5)
rng = np.random.default_rng(20261208)
for idx in q:  # noqa
    sub = [g[i] for i in idx]
    sub.sort(key=lambda x: x['fSum'])
    halves = np.array_split(np.arange(len(sub)), 2)
    for h in halves:
        for i in rng.choice(h, size=min(2, len(h)), replace=False):
            x = sub[i]
            if x['id'] not in seen:
                seen.add(x['id']); out.append(x)
json.dump([{k: x[k] for k in ('id', 'field', 'ra', 'dec', 'vsys', 'fSum', 'ellMaj', 'ellMin', 'ellPa', 'kinPa')} for x in out],
          open(sys.argv[2], 'w'), indent=1)
print(len(out), 'picked; ellMaj range', min(x['ellMaj'] for x in out), max(x['ellMaj'] for x in out))
