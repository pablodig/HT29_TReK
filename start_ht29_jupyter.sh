#!/bin/bash

srun --pty \
  --cpus-per-task=16 \
  --mem=100G \
  --time=08:00:00 \
  bash -lc '
    conda activate ht29_trek
    cd /groups/ac2248_gp/pd2853/projects/HT29_TReK
    jupyter lab --no-browser --ip=0.0.0.0 --port=9001
  '
