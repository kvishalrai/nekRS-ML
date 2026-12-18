#!/bin/bash
# GPU of an ML rank: local rank modulo num_gpus, shifted by offset
num_gpus=$1
offset=$2
shift 2
gpu=$((${PMI_LOCAL_RANK} % ${num_gpus} + ${offset}))
export CUDA_VISIBLE_DEVICES=$gpu
echo "RANK= ${PMI_RANK} LOCAL_RANK= ${PMI_LOCAL_RANK} gpu= ${gpu}"
exec "$@"
