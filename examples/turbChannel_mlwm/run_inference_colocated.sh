#!/bin/bash
# WMLES (turbChannel_inference.*) with the network MODEL served by the co-located database (RedisAI)
# Options: MODEL (required: TorchScript for CUDA, ONNX for CPU), BACKEND=CUDA|CPU, NSIM (nekRS ranks = GPUs), LOAD_EXP=True
BACKEND=${BACKEND:-CUDA}
LOAD_EXP=${LOAD_EXP:-False}
NSIM=${NSIM:-4}
[ -n "$MODEL" ] || { echo "set MODEL to the exported network (see README)"; exit 1; }

for ext in box par re2; do cp turbChannel_inference.$ext turbChannel.$ext; done

sim_arguments="--setup turbChannel.par --backend ${BACKEND}"
if [ "$BACKEND" = "CUDA" ]; then
  infer="inference.backend=TORCH inference.device=GPU inference.devices_per_node=${NSIM}"
else
  infer="inference.backend=ONNX inference.device=CPU inference.devices_per_node=1"
fi

python ssim_driver_marenostrum.py \
  database.load_exp=${LOAD_EXP} \
  sim.executable=$NEKRS_HOME/bin/nekrs run_args.simprocs=$NSIM run_args.simprocs_pn=$NSIM \
  sim.arguments="${sim_arguments}" \
  sim.copy_files=["./turbChannel.oudf","./turbChannel.usr","./turbChannel.par","./turbChannel.udf","./turbChannel.re2","./turbChannel.box","./affinity_nrs.sh"] \
  inference.model_path=${MODEL} $infer

for ext in box par re2; do rm turbChannel.$ext; done
