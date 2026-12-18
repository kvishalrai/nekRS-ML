# Periodic hill: wall-modeled LES with the wallModelML plugin

Wall-modeled LES (WMLES) of the periodic hill of Breuer et al. (2009) at
Re_b = U_b h / nu = 10595. U_b is the bulk velocity at the hill crest and h
is the hill height. The wall shear stress comes from the Reichardt law
through the `wallModelML` plugin, so the case runs without SmartSim.

## Set-up

- Domain 9h x 3.035h x 4.5h, periodic in x and z, walls at the bottom
  (hill) and the top.
- Mesh: 50 x 10 x 25 elements of order 7, uniform in the wall-normal
  direction (`periodicHill.re2` links to `../periodicHill/periodicHill.re2`;
  the `.usr` maps the box onto the hill).
- Flow rate: `constFlowRate = meanVelocity=0.72094661885`, the volume mean
  that gives U_b = 1 at the crest.
- SGS model: Vreman (`[SGSMODEL]`, C_s = 0.1). No other stabilisation.
- Walls: `shl` with the wall-model traction. The input is the instantaneous
  velocity at y_s = 0.1h along the wall normal of every wall node
  (`[WALLMODEL]`, see `../turbChannel_mlwm/README.md` for all keys).

The run starts from uniform flow. Statistics start at `statsStart` (100
h/U_b) and run to `endTime` (600 h/U_b). They are written every
`statsInterval` steps and at the last step. Each output holds the average
since `statsStart`.

## Running

```
nrsmpi periodicHill 4
```

On 4 NVIDIA H100 GPUs a time step (dt ≈ 5.6e-3 h/U_b) takes 0.04–0.05 s,
so the full run (about 1.1e5 steps) takes about 1.5 hours. With `startFrom` pointing to a developed field, a
shorter `endTime` is enough.

## Output

- `avgperiodicHill0.f*`: spanwise averages of `<u_i>`, `<p>`, and `<nu_t>`
  in the scalar slot.
- `rmsperiodicHill0.f*`: `<u_i u_i>`, `<p p>`, and the mean applied wall
  shear stress `<tau_w . t1>` in the scalar slot (zero away from the
  walls). t1 is the wall tangent of the plugin; on the hill wall it points
  downstream. C_f = 2 <tau_w . t1> / (rho U_b^2).
- `rm2periodicHill0.f*`: `<uv>`, `<uw>`, `<vw>`.
- `NekAvgData_2D.csv`: the same 13 averages on profiles at
  x/h = 0, 0.05, 0.5, 1, 2, ..., 8, one block per output.
- The log prints the wall-model monitor (mean u_tau and |tau_w|) every 10
  steps.

With this set-up the main recirculation bubble re-attaches at
x/h ≈ 2.8, against 4.6–4.7 in the DNS of Krank et al. (2018). The
equilibrium law does not capture the non-equilibrium flow after the
crest, and a data-driven wall model is one way to improve on it.

## Running a trained network

A network trained on WRLES data (for example with SOD2D) can replace the
Reichardt law:

1. Re-export it with the viscosity and sampling height of this case:
   `python ../turbChannel_mlwm/export_wall_model.py --trainer <dir> --model <model> --nu 9.43841e-5 --ys 0.1 --out model_jit.pt`.
2. Set `wm_inference_backend = smartredis` in `[WALLMODEL]`.
3. Run through the SmartSim driver, as in `../turbChannel_mlwm`
   (`run_inference_colocated.sh`). With several GPUs per node, set
   `inference.devices_per_node` to the number of GPUs.

The inputs of the network must match those of its training data
(`wm_project_normal`, `wm_witness_dist`, `wm_sample_field`).
