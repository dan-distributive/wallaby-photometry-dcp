#!/bin/bash
# two seeded serial CAAPR runs, 8 galaxy shards each
cd ~/w || exit 1
for RUN in runS1 runS2; do
  rm -rf $RUN && cp -r run $RUN && cd $RUN
  export PYTHONPATH=$HOME/ChrisFuncs:$HOME/CAAPR MPLBACKEND=Agg
  for k in 0 1 2 3 4 5 6 7; do
    nohup ~/mm/envs/caapr/bin/python tools_caapr_seeded.py out $k/8 > caapr-$k.log 2>&1 < /dev/null &
  done
  cd ~/w
done
echo started
