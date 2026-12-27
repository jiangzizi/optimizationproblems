#!/bin/bash
# Single visible CUDA device. Run from the folder holding parent.u64. Outputs
# and logs go to a new folder so that a numerical rerun preserves the originals.
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
out=${1:-trial}
mkdir "$out"
run(){
    tag=$1
    src=$2
    shift 2
    "${PYTHON:-python3}" -Bu polish.py "$src" "$out/$tag.u64" "$@" >"$out/$tag.log"
}
run a parent.u64
run b parent.u64 --exp 1.6 --mem 14 --margin 1000000000 --schedule 4e6:3000,1.6e6:3000,7e5:2500,2.5e5:2000,1e5:1400,3e4:1200,1e4:1000,3e3:800,1e3:800
run v2c "$out/b.u64" --exp 1.8 --mem 18 --margin 2000000000 --schedule 7e6:6000,3e6:5000,1.2e6:4500,5e5:4000,2e5:3000,8e4:2200,3e4:1700,1e4:1300,3e3:1000,1e3:700
run v2d "$out/v2c.u64" --exp 2.05 --mem 15 --margin 6000000000 --schedule 2e7:8200,9e6:8100,4e6:7400,1.6e6:6200,6e5:5300,2.4e5:4400,9e4:3600,3e4:2200,1e4:1700,3e3:1200,9e2:800,3e2:500
run v2e "$out/v2d.u64" --exp 2.1 --mem 18 --margin 17000000000 --schedule 4e7:9000,1.6e7:7800,7e6:7700,3e6:6500,1.3e6:5700,5e5:4400,1.6e5:3700,5e4:2800,1.2e4:2000,3e3:1200,7e2:900,1.2e2:500
