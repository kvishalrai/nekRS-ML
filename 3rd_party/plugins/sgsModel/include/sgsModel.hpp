#if !defined(nekrs_sgsmodel_hpp_)
#define nekrs_sgsmodel_hpp_

// Eddy-viscosity SGS model (Vreman 2004), see README.md.
// Header only, so it is compiled with the case's dfloat (FP64 or FP32).
//
// In the .udf:
//   UDF_LoadKernels: sgsModel::registerKernels(kernelInfo);
//   UDF_Setup:       sgsModel::setup();
// setup() installs nrs->userProperties (mu = mu0 + rho nu_t, rho = rho0).
// A case with its own userProperties calls sgsModel::setup(false) and
// sgsModel::updateProperties(time) from it.

#include "nrs.hpp"

#include <string>

namespace sgsModel
{

namespace detail
{
inline std::string model = "vreman";
inline dfloat cs = 0.1; // Vreman constant c = 2.5 Cs^2
inline dfloat mu0 = 0, rho0 = 1;
inline bool kernelsLoaded = false;
inline occa::kernel vremanKernel, propertiesKernel;
inline occa::memory o_nut;
} // namespace detail

// Call from UDF_LoadKernels
inline void registerKernels(occa::properties kernelInfo)
{
  const std::string file = getenv("NEKRS_HOME") + std::string("/3rd_party/sgsModel/kernels/sgsModel.okl");
  const std::string req = "sgsModel::";
  if (platform->options.compareArgs("REGISTER ONLY", "TRUE")) {
    platform->kernelRequests.add(req, file, kernelInfo);
  } else {
    detail::vremanKernel = platform->kernelRequests.load(req, "sgsVremanHex3D");
    detail::propertiesKernel = platform->kernelRequests.load(req, "sgsProperties");
    detail::kernelsLoaded = true;
  }
}

// nu_t of the current velocity
inline void computeNut(const occa::memory &o_U)
{
  using namespace detail;
  auto mesh = nrs->meshV;
  if (model == "vreman") {
    const dfloat c = 2.5 * cs * cs;
    const dfloat dd = (2.0 / mesh->N) * (2.0 / mesh->N);
    vremanKernel(mesh->Nelements, nrs->fieldOffset, c, dd, mesh->o_vgeo, mesh->o_D, o_U, o_nut);
  } else {
    platform->linAlg->fill(mesh->Nlocal, 0.0, o_nut);
  }
}

// mu = mu0 + rho0 nu_t, rho = rho0
inline void updateProperties(double time)
{
  using namespace detail;
  auto mesh = nrs->meshV;
  computeNut(nrs->fluid->o_U);
  propertiesKernel(mesh->Nlocal, mu0, rho0, o_nut, nrs->fluid->o_mue, nrs->fluid->o_rho);
}

inline void setup(bool setPropertiesCallback = true)
{
  using namespace detail;
  nekrsCheck(!kernelsLoaded, platform->comm.mpiComm(), EXIT_FAILURE, "%s\n",
             "sgsModel: call sgsModel::registerKernels(kernelInfo) in UDF_LoadKernels");
  platform->par->extract("sgsmodel", "model", model);
  platform->par->extract("sgsmodel", "vreman_cs", cs);
  nekrsCheck(model != "vreman" && model != "none", platform->comm.mpiComm(), EXIT_FAILURE,
             "[SGSMODEL] unknown model %s (vreman or none)\n", model.c_str());

  platform->options.getArgs("FLUID VISCOSITY", mu0);
  platform->options.getArgs("FLUID DENSITY", rho0);

  o_nut = platform->device.malloc<dfloat>(nrs->fieldOffset);
  platform->linAlg->fill(nrs->fieldOffset, 0.0, o_nut);

  if (setPropertiesCallback) {
    nrs->userProperties = &updateProperties;
  }
  if (platform->comm.mpiRank() == 0) {
    printf("sgsModel: %s", model.c_str());
    if (model == "vreman") {
      printf(", Cs %g (c = 2.5 Cs^2 = %g)", cs, 2.5 * cs * cs);
    }
    printf("\n");
  }
}

// nu_t of the last properties update, for output and averages
inline occa::memory o_nut()
{
  return detail::o_nut;
}

} // namespace sgsModel

#endif
