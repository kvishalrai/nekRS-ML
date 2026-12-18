# LES of a turbulent channel flow.

HiOCFD5 Testcase: WS2 / Resolution Fine (ID:MS1)
LES of a turbulent channel flow with Re_tau=550

Reference: 
[1] https://how5.cenaero.be/content/ws2-les-plane-channel-ret550 

[2] Myoungkyu Lee and Robert D. Moser,  
Direct numerical simulation of turbulent channel flow up to 
Re_tau = 5200, 2015, Journal of Fluid Mechanics, vol. 774, 
pp. 395-415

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
