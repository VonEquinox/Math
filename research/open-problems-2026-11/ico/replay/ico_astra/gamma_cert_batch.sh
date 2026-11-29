#!/bin/sh
set -e
while read -r q d; do key=$(echo $d|tr ' ' '_'); while [ ! -f ico_astra/partial_gamma_cones_${key}_1.json ]; do sleep 1; done
 if [ ! -f ico_astra/partial_gamma_cert_cones_${key}_1.json ]; then OPENBLAS_NUM_THREADS=1 python3 ico_astra/partial_gamma_verify.py 1 $d cone || exit 1; fi
done < $1
