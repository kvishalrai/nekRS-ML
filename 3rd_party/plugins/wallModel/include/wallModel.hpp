#if !defined(nekrs_wallmodel_hpp_)
#define nekrs_wallmodel_hpp_

// Algebraic wall model for WMLES (Reichardt law), see README.md.
// Header only, so it is compiled with the case's dfloat (FP64 or FP32).
//
// In the .udf:
//   UDF_LoadKernels: wallModel::registerKernels(kernelInfo);
//   UDF_Setup:       wallModel::setup();
//   UDF_ExecuteStep: wallModel::update(time, tstep);   (last)
// and udfNeumann in the okl section takes the traction from usrwrk 0..2.

#include "nrs.hpp"
#include "pointInterpolation.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

namespace wallModel
{

struct config_t {
  std::string law = "reichardt";
  std::vector<int> bIDs = {1};
  std::string sampleLocation = "witness";  // or face: node on the opposite face of the wall element
  dfloat witnessDist = 0.1;                // sampling distance from the wall (witness)
  std::string sampleField = "instantaneous"; // or walave
  dfloat periodWalave = 1.0;               // time filter of walave
  int stride = 1;                          // steps between updates
  bool costTimers = false;
  int costSkip = 100;
};

namespace detail
{
inline config_t cfg;
inline bool initialized = false;
inline bool kernelsLoaded = false;

inline int nWall = 0;   // wall nodes on this rank
inline dlong nAlloc = 1; // max(nWall, 1), stride of the sampled velocity
inline dfloat nu = 0, rho = 1;

// never deleted: findpts must not be freed after MPI_Finalize
inline pointInterpolation_t *interp = nullptr;
inline occa::kernel reichardtKernel, gatherKernel;

inline occa::memory o_wallN, o_wallT1; // nWall x 3
inline occa::memory o_wallToV;         // volume index of each wall node
inline occa::memory o_sampleToV;       // volume index of the opposite-face node (face)
inline occa::memory o_wallY;           // sampling height of each wall node
inline dfloat yMin = 0, yMax = 0;      // range of the sampling height
inline occa::memory o_witU;            // 3 x nAlloc, velocity at the sampling points
inline occa::memory o_utau, o_tauMag;  // nWall, for the monitor
inline occa::memory o_tauT1;           // volume field, tau_w . t1 at the wall nodes
inline occa::memory o_Uwal;            // walave filter of the velocity
inline bool walaveStarted = false;

inline int nUpdates = 0;
inline double costLaw = 0, costSample = 0, costIter = 0, tPrev = 0;
inline int costTimed = 0;

inline std::vector<int> parseIntList(const std::string &s)
{
  std::vector<int> out;
  std::string item;
  std::stringstream ss(s);
  while (std::getline(ss, item, ',')) {
    item.erase(std::remove_if(item.begin(), item.end(), ::isspace), item.end());
    if (!item.empty()) {
      out.push_back(std::stoi(item));
    }
  }
  return out;
}

inline void readConfig()
{
  auto par = platform->par;
  const std::string sec = "wallmodel";
  std::string ids;
  if (par->extract(sec, "wm_boundary_ids", ids)) {
    cfg.bIDs = parseIntList(ids);
  }
  par->extract(sec, "wm_law", cfg.law);
  par->extract(sec, "wm_sample_location", cfg.sampleLocation);
  par->extract(sec, "wm_witness_dist", cfg.witnessDist);
  par->extract(sec, "wm_sample_field", cfg.sampleField);
  par->extract(sec, "period_walave", cfg.periodWalave);
  par->extract(sec, "wm_update_stride", cfg.stride);
  par->extract(sec, "wm_cost_timers", cfg.costTimers);
  par->extract(sec, "wm_cost_skip", cfg.costSkip);

  auto check = [](bool ok, const std::string &msg) {
    nekrsCheck(!ok, platform->comm.mpiComm(), EXIT_FAILURE, "[WALLMODEL] %s\n", msg.c_str());
  };
  check(cfg.law == "reichardt", "wm_law must be reichardt");
  check(cfg.sampleField == "instantaneous" || cfg.sampleField == "walave",
        "wm_sample_field must be instantaneous or walave");
  check(cfg.sampleLocation == "witness" || cfg.sampleLocation == "face",
        "wm_sample_location must be witness or face");
  check(cfg.sampleLocation == "face" || cfg.witnessDist > 0, "wm_witness_dist must be > 0");
  check(cfg.stride >= 1, "wm_update_stride must be >= 1");
  check(!cfg.bIDs.empty(), "wm_boundary_ids is empty");
}

// t1 = x projected on the wall (z if the wall is nearly normal to x), as SOD2D
inline void wallTangent(const dfloat n[3], dfloat t1[3])
{
  dfloat ref[3] = {1, 0, 0};
  if (std::abs(n[0]) >= 0.9) {
    ref[0] = 0;
    ref[2] = 1;
  }
  const dfloat rn = ref[0] * n[0] + ref[1] * n[1] + ref[2] * n[2];
  for (int d = 0; d < 3; d++) {
    t1[d] = ref[d] - rn * n[d];
  }
  const dfloat m = std::sqrt(t1[0] * t1[0] + t1[1] * t1[1] + t1[2] * t1[2]);
  for (int d = 0; d < 3; d++) {
    t1[d] /= m;
  }
}

// wall nodes of the model boundaries and their sampling points
inline void setupWall()
{
  auto mesh = nrs->meshV;
  std::vector<dfloat> sgeo(mesh->o_sgeo.length());
  mesh->o_sgeo.copyTo(sgeo.data());
  auto [x, y, z] = mesh->xyzHost();

  const bool face = cfg.sampleLocation == "face";
  const int Nq = mesh->Nq;

  // per face: the reference coordinate (0 r, 1 s, 2 t) that is fixed, and its index
  std::vector<int> fixDir(mesh->Nfaces, -1), fixIdx(mesh->Nfaces, -1);
  for (int f = 0; f < mesh->Nfaces; f++) {
    for (int d = 0; d < 3; d++) {
      int stride = (d == 0) ? 1 : (d == 1) ? Nq : Nq * Nq;
      const int c0 = (mesh->faceNodes[f * mesh->Nfp] / stride) % Nq;
      bool fixed = true;
      for (int m = 1; m < mesh->Nfp; m++) {
        fixed = fixed && ((mesh->faceNodes[f * mesh->Nfp + m] / stride) % Nq == c0);
      }
      if (fixed) {
        fixDir[f] = d;
        fixIdx[f] = c0;
      }
    }
  }

  std::vector<dlong> wallToV, wallElem, sampleToV;
  std::vector<dfloat> wallN, wallT1, wallY, xs, ys, zs;
  for (dlong e = 0; e < mesh->Nelements; e++) {
    for (int f = 0; f < mesh->Nfaces; f++) {
      const int bID = mesh->EToB[f + mesh->Nfaces * e];
      if (std::find(cfg.bIDs.begin(), cfg.bIDs.end(), bID) == cfg.bIDs.end()) {
        continue;
      }
      for (int m = 0; m < mesh->Nfp; m++) {
        const dlong sk = e * mesh->Nfaces * mesh->Nfp + f * mesh->Nfp + m;
        const dlong idM = mesh->vmapM[sk];
        const dlong sid = mesh->Nsgeo * sk;
        // sgeo normal points out of the element, we want it into the fluid
        dfloat n[3] = {-sgeo[sid + NXID], -sgeo[sid + NYID], -sgeo[sid + NZID]};
        const dfloat nm = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int d = 0; d < 3; d++) {
          n[d] /= nm;
        }
        // drop round-off components; in FP32 they push points on periodic faces out of the mesh
        for (int d = 0; d < 3; d++) {
          if (std::abs(n[d]) < 1e-5) {
            n[d] = 0;
          }
        }
        const dfloat nm2 = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
        for (int d = 0; d < 3; d++) {
          n[d] /= nm2;
        }
        dfloat t1[3];
        wallTangent(n, t1);

        wallToV.push_back(idM);
        wallElem.push_back(e);
        for (int d = 0; d < 3; d++) {
          wallN.push_back(n[d]);
          wallT1.push_back(t1[d]);
        }
        if (face) {
          // mirror the fixed coordinate: node on the opposite face, same line
          const int d = fixDir[f];
          const int stride = (d == 0) ? 1 : (d == 1) ? Nq : Nq * Nq;
          const int l = idM - e * mesh->Np;
          const int c = (l / stride) % Nq;
          const dlong idS = e * mesh->Np + l + (Nq - 1 - 2 * c) * stride;
          const dfloat dx[3] = {x[idS] - x[idM], y[idS] - y[idM], z[idS] - z[idM]};
          const dfloat dn = dx[0] * n[0] + dx[1] * n[1] + dx[2] * n[2];
          const dfloat dl = std::sqrt(dx[0] * dx[0] + dx[1] * dx[1] + dx[2] * dx[2]);
          // wall-normal height; distance if the element is badly skewed
          sampleToV.push_back(idS);
          wallY.push_back((dn > 0.1 * dl) ? dn : dl);
        } else {
          wallY.push_back(cfg.witnessDist);
          xs.push_back(x[idM] + cfg.witnessDist * n[0]);
          ys.push_back(y[idM] + cfg.witnessDist * n[1]);
          zs.push_back(z[idM] + cfg.witnessDist * n[2]);
        }
      }
    }
  }
  nWall = wallToV.size();
  nAlloc = std::max(nWall, 1);

  auto toDevice = [](const std::vector<dfloat> &h, size_t n) {
    auto o = platform->device.malloc<dfloat>(n);
    if (!h.empty()) {
      o.copyFrom(h.data(), h.size());
    }
    return o;
  };
  o_wallN = toDevice(wallN, 3 * nAlloc);
  o_wallT1 = toDevice(wallT1, 3 * nAlloc);
  o_wallToV = platform->device.malloc<dlong>(nAlloc);
  if (nWall) {
    o_wallToV.copyFrom(wallToV.data(), nWall);
  }
  o_witU = platform->device.malloc<dfloat>(3 * nAlloc);
  o_utau = platform->device.malloc<dfloat>(nAlloc);
  o_tauMag = platform->device.malloc<dfloat>(nAlloc);
  o_wallY = toDevice(wallY, nAlloc);

  yMin = wallY.empty() ? 1e30 : *std::min_element(wallY.begin(), wallY.end());
  yMax = wallY.empty() ? 0 : *std::max_element(wallY.begin(), wallY.end());
  MPI_Allreduce(MPI_IN_PLACE, &yMin, 1, MPI_DFLOAT, MPI_MIN, platform->comm.mpiComm());
  MPI_Allreduce(MPI_IN_PLACE, &yMax, 1, MPI_DFLOAT, MPI_MAX, platform->comm.mpiComm());

  if (face) {
    o_sampleToV = platform->device.malloc<dlong>(nAlloc);
    if (nWall) {
      o_sampleToV.copyFrom(sampleToV.data(), nWall);
    }
    return;
  }

  // locate the points and interpolate the coordinates back; returns the points that came out wrong
  auto o_xyz = platform->device.malloc<dfloat>(3 * nrs->fieldOffset);
  o_xyz.copyFrom(mesh->o_x, mesh->Nlocal, 0 * nrs->fieldOffset);
  o_xyz.copyFrom(mesh->o_y, mesh->Nlocal, 1 * nrs->fieldOffset);
  o_xyz.copyFrom(mesh->o_z, mesh->Nlocal, 2 * nrs->fieldOffset);
  auto locate = [&]() {
    delete interp;
    interp = new pointInterpolation_t(mesh, platform->comm.mpiComm());
    interp->setPoints(xs, ys, zs);
    interp->find(pointInterpolation_t::VerbosityLevel::None);
    interp->eval(3, nrs->fieldOffset, o_xyz, nAlloc, o_witU);
    std::vector<dfloat> xyz(3 * nAlloc);
    o_witU.copyTo(xyz.data());
    std::vector<int> bad;
    const dfloat tol = 1e-4 * cfg.witnessDist;
    for (int p = 0; p < nWall; p++) {
      // written so that NaN counts as bad
      const bool ok = std::abs(xyz[0 * nAlloc + p] - xs[p]) < tol && std::abs(xyz[1 * nAlloc + p] - ys[p]) < tol &&
                      std::abs(xyz[2 * nAlloc + p] - zs[p]) < tol;
      if (!ok) {
        bad.push_back(p);
      }
    }
    return bad;
  };

  auto bad = locate();
  long long nBad = bad.size();
  MPI_Allreduce(MPI_IN_PLACE, &nBad, 1, MPI_LONG_LONG, MPI_SUM, platform->comm.mpiComm());
  if (nBad) {
    // FP32 findpts can return NaN for points on element edges; move these
    // a little towards the centre of their wall element and try again
    for (auto p : bad) {
      const dlong e = wallElem[p];
      dfloat c[3] = {0, 0, 0};
      for (int i = 0; i < mesh->Np; i++) {
        c[0] += x[e * mesh->Np + i] / mesh->Np;
        c[1] += y[e * mesh->Np + i] / mesh->Np;
        c[2] += z[e * mesh->Np + i] / mesh->Np;
      }
      xs[p] += 1e-4 * (c[0] - xs[p]);
      ys[p] += 1e-4 * (c[1] - ys[p]);
      zs[p] += 1e-4 * (c[2] - zs[p]);
    }
    bad = locate();
    long long nLeft = bad.size();
    MPI_Allreduce(MPI_IN_PLACE, &nLeft, 1, MPI_LONG_LONG, MPI_SUM, platform->comm.mpiComm());
    if (platform->comm.mpiRank() == 0) {
      printf("wallModel: %lld sampling points moved off element edges, %lld still not found\n", nBad, nLeft);
    }
    nBad = nLeft;
  }
  nekrsCheck(nBad > 0, platform->comm.mpiComm(), EXIT_FAILURE,
             "wallModel: %lld sampling points not found in the mesh\n", nBad);
}

inline double now()
{
  platform->device.finish();
  return MPI_Wtime();
}

inline void updateWalave()
{
  auto mesh = nrs->meshV;
  const auto fo = nrs->fieldOffset;
  if (!walaveStarted) {
    o_Uwal.copyFrom(nrs->fluid->o_U, 3 * fo);
    walaveStarted = true;
    return;
  }
  // exponential filter, as SOD2D: u_wal = dt/(dt+T) u + T/(dt+T) u_wal
  const dfloat dt = nrs->dt[0];
  const dfloat a = dt / (dt + cfg.periodWalave);
  for (int i = 0; i < 3; i++) {
    platform->linAlg->axpby(mesh->Nlocal, a, nrs->fluid->o_U, 1 - a, o_Uwal, i * fo, i * fo);
  }
}

inline void printCost()
{
  if (!cfg.costTimers || costTimed == 0) {
    return;
  }
  double loc[3] = {costIter / costTimed, costSample / costTimed, costLaw / costTimed}, glo[3];
  MPI_Allreduce(loc, glo, 3, MPI_DOUBLE, MPI_MAX, platform->comm.mpiComm());
  long long nw = nWall, nwg = 0;
  MPI_Allreduce(&nw, &nwg, 1, MPI_LONG_LONG, MPI_SUM, platform->comm.mpiComm());
  if (platform->comm.mpiRank() == 0) {
    printf("wallModel cost: %d steps, %lld wall points, per step (max over ranks) iter %.4e s, "
           "sample %.4e s, law %.4e s\n",
           costTimed, nwg, glo[0], glo[1], glo[2]);
  }
}
} // namespace detail

// Call from UDF_LoadKernels
inline void registerKernels(occa::properties kernelInfo)
{
  const std::string file = getenv("NEKRS_HOME") + std::string("/3rd_party/wallModel/kernels/wallModel.okl");
  const std::string req = "wallModel::";
  if (platform->options.compareArgs("REGISTER ONLY", "TRUE")) {
    platform->kernelRequests.add(req, file, kernelInfo);
  } else {
    detail::reichardtKernel = platform->kernelRequests.load(req, "wallModelReichardt");
    detail::gatherKernel = platform->kernelRequests.load(req, "wallModelGather");
    detail::kernelsLoaded = true;
  }
}

inline void setup()
{
  using namespace detail;
  nekrsCheck(!kernelsLoaded, platform->comm.mpiComm(), EXIT_FAILURE, "%s\n",
             "wallModel: call wallModel::registerKernels(kernelInfo) in UDF_LoadKernels");
  readConfig();

  dfloat mu = 0;
  platform->options.getArgs("FLUID VISCOSITY", mu);
  platform->options.getArgs("FLUID DENSITY", rho);
  nu = mu / rho;

  setupWall();

  // traction on the fluid in usrwrk slots 0..2, read by udfNeumann
  auto &o_usrwrk = platform->app->bc->o_usrwrk;
  if (o_usrwrk.size() < 3 * nrs->fieldOffset) {
    o_usrwrk.resize(3 * nrs->fieldOffset);
  }
  platform->linAlg->fill(o_usrwrk.size(), 0.0, o_usrwrk);

  o_tauT1 = platform->device.malloc<dfloat>(nrs->fieldOffset);
  platform->linAlg->fill(nrs->fieldOffset, 0.0, o_tauT1);
  if (cfg.sampleField == "walave") {
    o_Uwal = platform->device.malloc<dfloat>(3 * nrs->fieldOffset);
  }

  long long nwg = nWall;
  MPI_Allreduce(MPI_IN_PLACE, &nwg, 1, MPI_LONG_LONG, MPI_SUM, platform->comm.mpiComm());
  if (platform->comm.mpiRank() == 0) {
    if (cfg.sampleLocation == "face") {
      printf("wallModel: %s law, %lld wall nodes, sampling at the opposite face (y %g to %g), %s velocity",
             cfg.law.c_str(), nwg, yMin, yMax, cfg.sampleField.c_str());
    } else {
      printf("wallModel: %s law, %lld wall nodes, sampling at %g, %s velocity", cfg.law.c_str(), nwg,
             cfg.witnessDist, cfg.sampleField.c_str());
    }
    if (cfg.sampleField == "walave") {
      printf(" (period %g)", cfg.periodWalave);
    }
    printf(", nu %g\n", nu);
  }
  initialized = true;
}

// Call at the end of UDF_ExecuteStep. The call at tstep 0 sets the BC of the first step.
inline void update(double time, int tstep)
{
  using namespace detail;
  if (!initialized) {
    return;
  }
  if (cfg.sampleField == "walave") {
    updateWalave();
  }
  if (tstep % cfg.stride != 0) {
    return;
  }

  // timers skip the first costSkip steps; iter is the time between two updates
  const bool timed = cfg.costTimers && tstep > cfg.costSkip;
  const double t0 = timed ? now() : 0;

  const auto &o_U = (cfg.sampleField == "walave") ? o_Uwal : nrs->fluid->o_U;
  if (cfg.sampleLocation == "face") {
    if (nWall) {
      gatherKernel(nWall, nAlloc, nrs->fieldOffset, o_sampleToV, o_U, o_witU);
    }
  } else {
    // findpts eval is collective, every rank calls it
    interp->eval(3, nrs->fieldOffset, o_U, nAlloc, o_witU);
  }
  const double t1 = timed ? now() : 0;

  if (nWall) {
    reichardtKernel(nWall, nAlloc, nrs->fieldOffset, nu, rho, o_wallY, o_witU, o_wallN, o_wallT1,
                    o_wallToV, o_utau, o_tauMag, o_tauT1, platform->app->bc->o_usrwrk);
  }
  if (timed) {
    const double t2 = now();
    if (tPrev > 0) {
      costIter += t0 - tPrev;
      costSample += t1 - t0;
      costLaw += t2 - t1;
      costTimed++;
    }
    tPrev = t2;
  }

  // monitor every 10 updates: wall means of u_tau and |tau_w|
  if (nUpdates++ % 10 == 0) {
    std::vector<dfloat> ut(nAlloc), tm(nAlloc);
    o_utau.copyTo(ut.data());
    o_tauMag.copyTo(tm.data());
    double s[3] = {0, 0, (double)nWall};
    for (int n = 0; n < nWall; n++) {
      s[0] += ut[n];
      s[1] += tm[n];
    }
    MPI_Allreduce(MPI_IN_PLACE, s, 3, MPI_DOUBLE, MPI_SUM, platform->comm.mpiComm());
    if (platform->comm.mpiRank() == 0) {
      printf("wallModel: step %d time %.6e  mean u_tau %.6e  mean |tau_w| %.6e\n", tstep, time, s[0] / s[2],
             s[1] / s[2]);
    }
  }

  if (nrs->lastStep) {
    printCost();
  }
}

// tau_w . t1 at the wall nodes (zero elsewhere), for wall statistics
inline occa::memory o_wallShearT1()
{
  return detail::o_tauT1;
}

} // namespace wallModel

#endif
