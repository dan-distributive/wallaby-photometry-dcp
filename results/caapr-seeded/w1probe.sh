#!/bin/bash
cd ~/w && rm -rf probe && mkdir probe && cp -r run/maps run/CAAPR_Band_Table.csv run/tools_caapr_seeded.py probe/
head -1 run/CAAPR_Source_Table.csv > probe/CAAPR_Source_Table.csv; grep "^J130718-130903," run/CAAPR_Source_Table.csv >> probe/CAAPR_Source_Table.csv
cd probe && export PYTHONPATH=$HOME/ChrisFuncs:$HOME/CAAPR MPLBACKEND=Agg
~/mm/envs/caapr/bin/python tools_caapr_seeded.py out > log.txt 2>&1
grep "CAAPR-GALAXY" log.txt
grep -o '"\[J130718-130903_[A-Za-z0-9_.]*\] Commencing determination of appropriate axial' log.txt | head -3
grep "Commencing determination of appropriate axial" log.txt | sed 's/\].*//' | tr '\n' ' '; echo
~/mm/envs/caapr/bin/python -c "
import json; d=json.load(open('out/J130718-130903/results.json'))
for e in d['exceptions']: print(e['stage'], e['band']); print(e['traceback'])
print('combined', d['full'].get('combined'))"
