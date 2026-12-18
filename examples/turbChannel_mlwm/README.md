# Turbulent channel: training data and WMLES with a data-driven wall model

Channel flow at Re_tau = 950 (half-height delta = 1, nu = 1/19000) with the
Vreman SGS model (`[SGSMODEL]`) and the `wallModelML` plugin (`[WALLMODEL]`).
One `.udf`/`.oudf`/`.usr` serves both steps; the `.par`, `.box` and `.re2`
of each step are copied to `turbChannel.*` by its run script.

| Step | Files | Walls | Mesh |
|---|---|---|---|
| Training data | `turbChannel_train.*` | no-slip (resolved LES) | 36 x 16 x 18, p = 6, tanh-stretched in y |
| WMLES | `turbChannel_inference.*` | `shl` with the model traction | 16^3, p = 6, uniform |

The training run drives the flow at constant flow rate; the WMLES at the
mean pressure gradient of Re_tau = 950, as SOD2D. Without `startFrom`, the
run starts from a Reichardt profile with a small perturbation.

## Training data

```
BACKEND=CUDA NSIM=4 SINK_ARGS="--max-samples 2000" ./run_train_colocated.sh
```

nekRS sends a sample every `wm_leapwitsave` steps to the co-located
SmartSim database; `wm_witness_sink.py` writes them to `wm_witness.h5` in
the SOD2D layout and stops the run after `--max-samples` samples. Without
SmartSim, set `wm_smartredis_transfer = false` and `wm_witness_save = true`
(nekRS built with `-DENABLE_HDF5=ON`) and run nekRS directly.

Database protocol (`src/plugins/smartRedis.cpp`): `wm_meta`,
`tensorInfo.<rank>` and `wm_static.<rank>` once at set-up; per sample
`x.<rank>.<step>`, then `wm_sample.<i>` = [step, time]; `wm_done` =
[n_samples] at the end. The sink deletes each sample after writing it.

`wm_witness.h5` (as SOD2D): `input_XX`/`output_XX` (npts, nt), `time` and
`istep` (nt), `nu`, `y_s` (npts, K), `wall_xyz`, `wall_normal`,
`wall_tangent1`, `wall_tangent2` (npts, 3), `nwit_per_wall` = K,
`sample_instantaneous`, `nwitPar`/`nwitOffset` (nranks). Points are ordered
by rank, then by local wall node.

## Training and export

Train with the SOD2D trainer (`trainer_wall_model_offline.py`), which reads
`wm_witness.h5` directly. The exported network carries the `nu` and `y_s`
of its training data as constants. To run it in a case with another `nu`
or `y_s`, re-export it without retraining:

```
MPI4PY_RC_INITIALIZE=false python export_wall_model.py --trainer <dir of trainer_wall_model_offline.py> \
    --model <dir>/<name> --nu 5.2631579e-5 --ys 0.1 --out model_jit.pt
```

Use the torch version of the RedisAI backend that will load the model
(torch 2.3.1 in the MN5 `smartsim-nvhpc` environment).

## WMLES

```
BACKEND=CUDA NSIM=4 MODEL=model_jit.pt ./run_inference_colocated.sh
```

The network runs in the co-located RedisAI, one copy per GPU. With
`wm_inference_backend = reichardt` in `turbChannel_inference.par`, the same
case runs with the Reichardt law and without SmartSim
(`mpirun -n 4 nekrs --setup turbChannel.par` after copying the inference
files to `turbChannel.*`).

Statistics: `NekAvgData_1D.csv` holds the x-z averages over windows of
`statsInterval` steps (columns `<u_i>`, `<p>`, `<u_i u_j>`, `<pp>`, `<nu_t>`).
The log prints `monitor:` lines (bulk velocity, resolved u_tau) and the
wall-model monitor (mean u_tau and |tau_w| applied).

## ML wall model (`src/plugins/wallModelML`)

The wall model uses the SOD2D data layout (sod2d_smart, branch
203-ml-for-wall-models), so the same trainer, analysis scripts and exported
model work with both codes.

- Per wall node and off-wall point k = 1..K, at y_k = (k/K) wm_witness_dist
  along the inward normal, there are seven input columns:
  `u_1 u_2 u_3 | dp/dx_1 dp/dx_2 dp/dx_3 | u_tau^Reichardt(|u_t|, y_k, nu)`.
- The training target is the tangential wall traction 2 mu_eff S . n (three columns).
- Vectors are in global axes, or in the wall frame (t1, n, t2) with
  `wm_project_normal = true`. t1 is x projected on the wall (z where
  |n_x| >= 0.9), n points into the fluid, t2 = t1 x n.
- Inputs and target come from the same field: the instantaneous u/p, or the
  `walave` exponential filter dt/(dt + period_walave), as in SOD2D.
- Sampling, the Reichardt law and the wall-shear BC run on the device. The
  BC is the traction on the fluid, in global axes, in `nrs->o_usrwrk` slots 0..2.

### Case set-up

1. `.udf`: `#include "plugins/wallModelML.hpp"`, which also builds the plugin
   kernels. Call `wallModelML::setup(nrs)` in `UDF_Setup` and
   `wallModelML::executeStep(nrs, time, tstep)` at the end of `UDF_ExecuteStep`.
2. `.oudf`: in inference, the walls are `shl` and the traction is projected
   on the face tangents, `bc->tr1 = usrwrk0*t1x + ...` (see `turbChannel.oudf`).
3. Only the device copy `nrs->o_usrwrk` holds the BC. For statistics of the
   applied stress, use `wallModelML::o_wallShearT1()`, the device field of
   tau_w . t1 at the wall nodes, instead of the host `nrs->usrwrk`.
4. Inference through SmartSim on several GPUs per node: set
   `inference.devices_per_node` in the driver configuration. Each rank then
   uses the copy of the model on its own GPU.

### `.par` keys

```
[WALLMODEL]
wm_mode               = train | infer | none
wm_boundary_ids       = 1                       # comma separated bIDs
wm_witness_dist       = 0.1
wm_num_offwall_points = 1
wm_sample_field       = instantaneous | walave
period_walave         = 1.0
wm_project_normal     = false
wm_leapwitsave        = 10                      # training: steps between samples
wm_infer_stride       = 1                       # inference: steps between updates
wm_inference_backend  = smartredis | reichardt
wm_infer_dtype        = float32 | float64       # float32 runs SOD2D-exported models unchanged
wm_smartredis_transfer  = true                  # training: stream samples to the SmartSim DB
wm_witness_save         = false                 # training: write wm_witness.h5 (-DENABLE_HDF5=ON)
wm_witness_h5_file_name = wm_witness.h5
wm_continue_witness     = false                 # append to an existing file on restart
wm_witness_flush        = 10                    # samples buffered between writes
wm_witness_dtype        = float32 | float64
wm_cost_timers          = false                 # inference: print the per-step cost of each stage at the last step
wm_cost_skip            = 100                   # steps not timed at the start
```
