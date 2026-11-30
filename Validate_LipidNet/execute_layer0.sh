#!/bin/bash
path=12
for i in {0..450..50}; do
    nohup python validateLipidNet.py $path L0 $i &> output.out &
    echo $i
done
wait
echo Finished