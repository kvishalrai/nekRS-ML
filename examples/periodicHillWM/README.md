# WMLES of the periodic hill at Re_b=10595
# using the algebraic wall model and the Vreman SGS model

50x10x25 elements of order 7, uniform in the wall-normal direction. Both
walls take the Reichardt-law traction from the instantaneous velocity at
0.1h. The flow starts uniform; averages start at `statsStart`.

Run `gunzip periodicHill.re2.gz` first. Averages are written every
`statsInterval` steps and at the end: the tavg field files, z-averaged
profiles at x/h = 0, 0.05, 0.5, 1, ..., 8 in `NekAvgData_2D.csv` and
<tau_w . t1> along the lower wall in `wallShear.csv` (separation and
reattachment where it changes sign).

Reference:
[1] M. Breuer, N. Peller, Ch. Rapp, M. Manhart, Comput. Fluids 38 (2009) 433-457
[2] B. Krank, M. Kronbichler, W. A. Wall, Int. J. Heat Fluid Flow 70 (2018) 79-97
