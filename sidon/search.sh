#!/bin/bash
set -eu
out=${1:-trial}
mkdir "$out"
cp NR.bin "$out/NR.bin"
run(){
    tag=$1
    src=$2
    shift 2
    "${PYTHON:-python3}" -Bu optimize.py "$out/$src.bin" "$out/$tag.bin" "$@" > "$out/$tag.log"
}
run D NR --schedule 3e12:6800,1e12:3400,3e11:2000,6e10:1200,1e10:1000,1e9:800 --cycles 7 --mem 22 --exp .60
run E D --schedule 1.5e12:5800,5e11:3200,1.25e11:1600,3e10:800,4e9:600 --cycles 5 --mem 24 --exp .69
run F E --schedule 2e12:5600,6e11:2300,1.5e11:1400,4e10:800,5e9:600 --cycles 4 --mem 22 --exp .65
