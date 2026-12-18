# Turbulent channel: WMLES with the equilibrium wall model

Channel flow at Re_tau = 950 (half-height delta = 1, nu = 1/19000, constant
flow rate U_b = 1) on 16^3 elements of order 6. The wall shear stress comes
from the Reichardt law through the `wallModelML` plugin
(`wm_inference_backend = reichardt`), so no SmartSim is needed. The walls
are `shl` with the model traction, and HPF regularisation stabilises the
resolved flow (no SGS model).

The input is the velocity at y_s = 0.1 delta along the wall normal,
averaged in time with the exponential filter of SOD2D (`wm_sample_field =
walave`, `period_walave = 10`). The same plugin, with a trained network,
is used in `../turbChannel_mlwm`; its README lists all `[WALLMODEL]` keys.

## Running

```
gunzip -k turbChannel.re2.gz base.fld.gz
nrsmpi turbChannel 4
```

The run restarts from `base.fld`, a developed channel field.

## Output

`NekAvgData_1D.csv` holds the x-z averages of `<u_i>`, `<p>`, `<u_i u_j>`
and `<pp>` over windows of `statsInterval` steps. The wall-model monitor in
the log prints the mean u_tau applied by the model. To compare the last
window with the DNS profiles in `Re950_DNS.dat`:

```
python plot_channel_data.py --utau <mean u_tau of the monitor>
```
