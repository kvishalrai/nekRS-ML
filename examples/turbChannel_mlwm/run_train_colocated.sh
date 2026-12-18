#!/bin/bash
# Training data: nekRS (turbChannel_train.*) streams samples to the co-located database; wm_witness_sink.py writes wm_witness.h5
# Options: BACKEND=CUDA|CPU, NSIM (nekRS ranks), LOAD_EXP=True (reuse the nekRS-ML run dir), SINK_ARGS (e.g. "--max-samples 2000")
BACKEND=${BACKEND:-CUDA}
LOAD_EXP=${LOAD_EXP:-False}
NSIM=${NSIM:-4}
SINK_ARGS=${SINK_ARGS:-}

for ext in box par re2; do cp turbChannel_train.$ext turbChannel.$ext; done

sim_arguments="--setup turbChannel.par --backend ${BACKEND}"
sim_affinity=""
[ "$BACKEND" = "CUDA" ] && sim_affinity="sim.affinity=./affinity_nrs.sh"

python ssim_driver_marenostrum.py \
  database.load_exp=${LOAD_EXP} \
  sim.executable=$NEKRS_HOME/bin/nekrs run_args.simprocs=$NSIM run_args.simprocs_pn=$NSIM \
  sim.arguments="${sim_arguments}" $sim_affinity \
  sim.link_files=["./turbChannel.oudf","./turbChannel.usr","./turbChannel.par","./turbChannel.udf","./turbChannel.re2","./turbChannel.box","./affinity_nrs.sh"] \
  train.executable="${PWD}/wm_witness_sink.py --h5file ${PWD}/wm_witness.h5 ${SINK_ARGS}" \
  run_args.mlprocs=1 run_args.mlprocs_pn=1 \
  train.device=cpu train.affinity=./affinity_ml.sh

for ext in box par re2; do rm turbChannel.$ext; done
