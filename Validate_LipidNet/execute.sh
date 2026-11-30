#!/bin/bash
for path in 4; do
    nohup python3 validateLipidNet.py $path HP THRESHOLD 20 &> outputT20.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 21 &> outputT21.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 22 &> outputT22.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 23 &> outputT23.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 24 &> outputT24.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 25 &> outputT25.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 26 &> outputT26.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 27 &> outputT27.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 28 &> outputT28.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 29 &> outputT29.out &
    nohup python3 validateLipidNet.py $path HP THRESHOLD 30 &> outputT30.out &
    nohup python3 validateLipidNet.py $path HP MAXIMAL_PATTERN_SIZE 2 &> outputMP2.out &
    nohup python3 validateLipidNet.py $path HP MAXIMAL_PATTERN_SIZE 3 &> outputMP3.out &
    nohup python3 validateLipidNet.py $path HP MAXIMAL_PATTERN_SIZE 4 &> outputMP4.out &
    nohup python3 validateLipidNet.py $path HP MAXIMAL_PATTERN_SIZE 5 &> outputMP5.out &
    nohup python3 validateLipidNet.py $path HP MAXIMAL_PATTERN_SIZE 6 &> outputMP6.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 2 &> outputMC2.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 3 &> outputMC3.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 4 &> outputMC4.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 5 &> outputMC5.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 6 &> outputMC6.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 7 &> outputMC7.out &
    nohup python3 validateLipidNet.py $path HP MAX_BACK_COUNT 8 &> outputMC8.out &
    wait
    echo $path
    echo Finished
done