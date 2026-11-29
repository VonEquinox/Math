#!/bin/sh
set -e
while read -r q d; do key=$(echo $d|tr ' ' '_'); if [ ! -f ico_astra/partial_gamma_${key}_1.json ]; then OPENBLAS_NUM_THREADS=1 python3 ico_astra/partial_gamma_scout.py --raw $d; fi
 if [ ! -f ico_astra/partial_gamma_cones_${key}_1.json ]; then OPENBLAS_NUM_THREADS=1 python3 ico_astra/partial_gamma_cones.py $d; fi
done < $1
