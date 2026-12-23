# WMLES of a turbulent channel flow at Re_tau=950
# using the algebraic wall model (wallModel plugin)

16x16x16 elements of order 6, constant flow rate, HPF-RT regularization.
The walls take the Reichardt-law traction from the velocity at 0.1 delta,
filtered in time (`wm_sample_field = walave`).

Run `gunzip channel.re2.gz base.fld.gz` first. The log prints the mean u_tau
of the wall model every 10 updates. `NekAvgData_1D.csv` holds x-z averaged
profiles over windows of `statsInterval` steps; compare the last one with
the DNS by

```
python plot_channel_data.py --utau <mean u_tau>
```

Reference:
[1] J. C. del Alamo, J. Jimenez, P. Zandonade, R. D. Moser, J. Fluid Mech. 500 (2004) 135-144
