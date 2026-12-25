# Algebraic wall model for WMLES

At every wall node the velocity is sampled at `wm_witness_dist` along the
wall normal, u_tau follows from the Reichardt law (Newton iterations, as in
SOD2D) and the wall shear stress is applied as a traction. Below y+ = 5 the
linear law is used. Sampling, law and traction run on the device.

The code is header only (`include/wallModel.hpp`) and is compiled with the
case, so FP64 and FP32 builds both work.

## Usage

par:
```
userSections = WALLMODEL

[FLUID VELOCITY]
boundaryTypeMap = zeroDirichletN/udfNeumann, ...

[WALLMODEL]
wm_boundary_ids = 1               # boundary IDs with the wall model, comma separated
wm_sample_location = witness      # witness: wm_witness_dist along the normal; face: opposite-face node
wm_witness_dist = 0.1             # sampling distance from the wall (witness)
wm_sample_field = instantaneous   # or walave: velocity filtered in time
period_walave = 1.0               # filter period for walave
wm_update_stride = 1              # steps between updates
wm_cost_timers = false            # print the cost per step at the end of the run
wm_cost_skip = 100                # steps not timed
```

udf:
```
#include "wallModel.hpp"

#ifdef __okl__
void udfNeumann(bcData *bc)
{
  const dfloat tx = bc->usrwrk[bc->idxVol + 0 * bc->fieldOffset];
  const dfloat ty = bc->usrwrk[bc->idxVol + 1 * bc->fieldOffset];
  const dfloat tz = bc->usrwrk[bc->idxVol + 2 * bc->fieldOffset];
  bc->tr1 = tx * bc->t1x + ty * bc->t1y + tz * bc->t1z;
  bc->tr2 = tx * bc->t2x + ty * bc->t2y + tz * bc->t2z;
}
#endif

void UDF_LoadKernels(deviceKernelProperties &kernelInfo) { wallModel::registerKernels(kernelInfo); }
void UDF_Setup() { wallModel::setup(); }
void UDF_ExecuteStep(double time, int tstep) { ...; wallModel::update(time, tstep); }
```

With `wm_sample_location = face` each wall node samples the node on the
opposite face of its wall element, on the same reference line, at height
(x_s - x_w) . n (as SOD2D `ex_type_face`). No point search is needed, so it
works where witness points would fall outside the mesh (concave corners).

`update` goes last in `UDF_ExecuteStep`, so the model sees the end-of-step
field; the call at step 0 sets the traction for the first step. The traction
is kept in `usrwrk` slots 0..2 (resized if needed). `wallModel::o_wallShearT1()`
returns tau_w . t1 at the wall nodes for statistics; t1 is the wall-parallel
direction closest to x.

See `examples/turbChannelWM` and `examples/periodicHillWM`.

Reference:
[1] H. Reichardt, ZAMM 31 (1951) 208-219
