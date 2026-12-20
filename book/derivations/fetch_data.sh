#!/bin/sh
# Downloads the public data used by the fits of Chapters 4 and 8 into derivations/data/.
set -e
cd "$(dirname "$0")"; mkdir -p data; cd data
B=https://raw.githubusercontent.com/CobayaSampler/bao_data/master/desi_bao_dr2
curl --retry 2 -fsSLO $B/desi_gaussian_bao_ALL_GCcomb_mean.txt
curl --retry 2 -fsSLO $B/desi_gaussian_bao_ALL_GCcomb_cov.txt
P='https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/main/Pantheon%2B_Data/4_DISTANCES_AND_COVAR'
curl --retry 2 -fsSL -o pp.dat "$P/Pantheon%2BSH0ES.dat"
curl --retry 2 -fsSL -o pp.cov "$P/Pantheon%2BSH0ES_STAT%2BSYS.cov"
sha256sum -c ../data.sha256
echo "data ready in $(pwd)"
