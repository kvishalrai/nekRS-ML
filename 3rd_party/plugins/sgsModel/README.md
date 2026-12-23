# Eddy-viscosity SGS model (Vreman)

Sets the momentum viscosity to mu = mu0 + rho nu_t, with nu_t from the
Vreman model. The filter width is taken per reference direction of the
element, (2/N) dx/dr. nu_t is evaluated in the properties callback from the
current velocity.

The code is header only (`include/sgsModel.hpp`) and is compiled with the
case, so FP64 and FP32 builds both work.

## Usage

par:
```
userSections = SGSMODEL

[PROBLEMTYPE]
equation = navierStokes+variableViscosity

[SGSMODEL]
model = vreman     # or none
vreman_cs = 0.1    # c = 2.5 Cs^2
```

udf:
```
#include "sgsModel.hpp"

void UDF_LoadKernels(deviceKernelProperties &kernelInfo) { sgsModel::registerKernels(kernelInfo); }
void UDF_Setup() { sgsModel::setup(); }
```

`setup()` installs `nrs->userProperties`. A case with its own properties
callback calls `sgsModel::setup(false)` and `sgsModel::updateProperties(time)`
from it. `sgsModel::o_nut()` gives nu_t for output or averages.

See `examples/periodicHillWM`.

Reference:
[1] A. W. Vreman, Phys. Fluids 16 (2004) 3670-3681
