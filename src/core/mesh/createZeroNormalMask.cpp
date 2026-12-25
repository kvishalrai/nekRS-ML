#include "platform.hpp"
#include "mesh.h"
#include "ellipticBcTypes.h"
#include "mesh3D.h"
#include <algorithm>
#include <cmath>

static std::vector<int> createEToBV(const mesh_t* mesh, const std::vector<int>& EToB)
{
  const int largeNumber = 1 << 20;

  std::vector<int> EToBV(mesh->Nlocal, largeNumber);
  for (dlong e = 0; e < mesh->Nelements; e++) {
    for (int f = 0; f < mesh->Nfaces; f++) {
      int bc = EToB[f + e * mesh->Nfaces];
      if (bc > 0) {
        for (int n = 0; n < mesh->Nfp; n++) {
          int fid = mesh->faceNodes[n + f * mesh->Nfp];
          EToBV[fid + e * mesh->Np] = std::min(bc, EToBV[fid + e * mesh->Np]);
        }
      }
    }
  }

  ogsGatherScatter(EToBV.data(), ogsInt, ogsMin, mesh->ogs);

  for (dlong n = 0; n < mesh->Nlocal; n++) {
    if (EToBV[n] == largeNumber) {
      EToBV[n] = 0;
    }
  }

  return EToBV;
}

// eigenvalues (descending) and eigenvectors (columns of V) of a symmetric 3x3 matrix, Jacobi sweeps
static void symEig3(double A[3][3], double lam[3], double V[3][3])
{
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      V[i][j] = (i == j);
    }
  }
  for (int sweep = 0; sweep < 50; sweep++) {
    const double off = A[0][1] * A[0][1] + A[0][2] * A[0][2] + A[1][2] * A[1][2];
    if (off < 1e-30) {
      break;
    }
    for (int p = 0; p < 2; p++) {
      for (int q = p + 1; q < 3; q++) {
        if (std::abs(A[p][q]) < 1e-300) {
          continue;
        }
        const double theta = (A[q][q] - A[p][p]) / (2 * A[p][q]);
        const double t = (theta >= 0 ? 1 : -1) / (std::abs(theta) + std::sqrt(theta * theta + 1));
        const double c = 1 / std::sqrt(t * t + 1), sn = t * c;
        for (int k = 0; k < 3; k++) {
          const double akp = A[k][p], akq = A[k][q];
          A[k][p] = c * akp - sn * akq;
          A[k][q] = sn * akp + c * akq;
        }
        for (int k = 0; k < 3; k++) {
          const double apk = A[p][k], aqk = A[q][k];
          A[p][k] = c * apk - sn * aqk;
          A[q][k] = sn * apk + c * aqk;
        }
        for (int k = 0; k < 3; k++) {
          const double vkp = V[k][p], vkq = V[k][q];
          V[k][p] = c * vkp - sn * vkq;
          V[k][q] = sn * vkp + c * vkq;
        }
      }
    }
  }
  int idx[3] = {0, 1, 2};
  std::sort(idx, idx + 3, [&](int a, int b) { return A[a][a] > A[b][b]; });
  double W[3][3];
  for (int j = 0; j < 3; j++) {
    lam[j] = A[idx[j]][idx[j]];
    for (int i = 0; i < 3; i++) {
      W[i][j] = V[i][idx[j]];
    }
  }
  for (int i = 0; i < 3; i++) {
    for (int j = 0; j < 3; j++) {
      V[i][j] = W[i][j];
    }
  }
}

// Concave edges between unaligned (zero normal) faces.
// The averaged normal leaves one wall-normal direction free where two faces meet at a
// sharp concave edge (e.g. symmetry plane / body, wing / fuselage junction), so flow
// leaks through both faces there. At such nodes keep only the velocity along the edge,
// and none where three or more face directions meet. Convex edges (flow turning around
// a leading edge or tip) keep the averaged normal. Feature angle: [MESH] slipEdgeAngle
// in degrees (default 30, 0 turns it off).
static void constrainConcaveEdges(mesh_t *mesh,
                                  dlong fieldOffset,
                                  const std::vector<int> &EToB,
                                  const std::vector<int> &EToBV,
                                  occa::memory &o_mask)
{
  double angle = 30;
  platform->options.getArgs("MESH SLIP EDGE ANGLE", angle);
  if (angle <= 0) {
    return;
  }
  const double cosHalf = std::cos(0.5 * angle * M_PI / 180);
  const double sinHalf = std::sin(0.5 * angle * M_PI / 180);

  const int Nfp = mesh->Nfp;
  const int Nsgeo = mesh->Nsgeo;
  const dlong Nlocal = mesh->Nlocal;
  const auto ZN = ellipticBcType::ZERO_NORMAL;

  std::vector<dfloat> sgeo(mesh->o_sgeo.length());
  mesh->o_sgeo.copyTo(sgeo.data());
  std::vector<dlong> vmapM(mesh->o_vmapM.length());
  mesh->o_vmapM.copyTo(vmapM.data());
  const auto xyz = mesh->xyzHost();
  const auto &x = std::get<0>(xyz);
  const auto &y = std::get<1>(xyz);
  const auto &z = std::get<2>(xyz);

  // per node: sum n (3), count, sum n n^T (6), sum of unit directions to the face centres (3)
  std::vector<std::vector<dfloat>> acc(13, std::vector<dfloat>(Nlocal, 0));
  auto faceCentre = [&](dlong e, int f, double c[3]) {
    c[0] = c[1] = c[2] = 0;
    for (int m = 0; m < Nfp; m++) {
      const dlong id = vmapM[e * mesh->Nfaces * Nfp + f * Nfp + m];
      c[0] += x[id];
      c[1] += y[id];
      c[2] += z[id];
    }
    for (int d = 0; d < 3; d++) {
      c[d] /= Nfp;
    }
  };
  auto unitTo = [&](const double c[3], dlong id, double d[3]) {
    d[0] = c[0] - x[id];
    d[1] = c[1] - y[id];
    d[2] = c[2] - z[id];
    const double mag = std::sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
    if (mag == 0) {
      d[0] = d[1] = d[2] = 0;
      return;
    }
    for (int k = 0; k < 3; k++) {
      d[k] /= mag;
    }
  };

  for (dlong e = 0; e < mesh->Nelements; e++) {
    for (int f = 0; f < mesh->Nfaces; f++) {
      if (EToB[f + e * mesh->Nfaces] != ZN) {
        continue;
      }
      double c[3];
      faceCentre(e, f, c);
      for (int m = 0; m < Nfp; m++) {
        const dlong sid = e * mesh->Nfaces * Nfp + f * Nfp + m;
        const dlong id = vmapM[sid];
        const double n[3] = {sgeo[sid * Nsgeo + NXID], sgeo[sid * Nsgeo + NYID], sgeo[sid * Nsgeo + NZID]};
        double d[3];
        unitTo(c, id, d);
        acc[0][id] += n[0];
        acc[1][id] += n[1];
        acc[2][id] += n[2];
        acc[3][id] += 1;
        acc[4][id] += n[0] * n[0];
        acc[5][id] += n[0] * n[1];
        acc[6][id] += n[0] * n[2];
        acc[7][id] += n[1] * n[1];
        acc[8][id] += n[1] * n[2];
        acc[9][id] += n[2] * n[2];
        acc[10][id] += d[0];
        acc[11][id] += d[1];
        acc[12][id] += d[2];
      }
    }
  }
  for (auto &a : acc) {
    ogsGatherScatter(a.data(), ogsDfloat, ogsAdd, mesh->ogs);
  }

  auto avgNormal = [&](dlong id, double n[3]) {
    n[0] = acc[0][id];
    n[1] = acc[1][id];
    n[2] = acc[2][id];
    const double mag = std::sqrt(n[0] * n[0] + n[1] * n[1] + n[2] * n[2]);
    for (int k = 0; k < 3; k++) {
      n[k] /= mag;
    }
  };

  // largest deviation of a face normal from the average, and whether every face bends towards the fluid
  std::vector<dfloat> cosMin(Nlocal, 1), bendMax(Nlocal, -1);
  for (dlong e = 0; e < mesh->Nelements; e++) {
    for (int f = 0; f < mesh->Nfaces; f++) {
      if (EToB[f + e * mesh->Nfaces] != ZN) {
        continue;
      }
      double c[3];
      faceCentre(e, f, c);
      for (int m = 0; m < Nfp; m++) {
        const dlong sid = e * mesh->Nfaces * Nfp + f * Nfp + m;
        const dlong id = vmapM[sid];
        double na[3], d[3];
        avgNormal(id, na);
        unitTo(c, id, d);
        const double cn = na[0] * sgeo[sid * Nsgeo + NXID] + na[1] * sgeo[sid * Nsgeo + NYID] +
                          na[2] * sgeo[sid * Nsgeo + NZID];
        // sgeo normals point out of the fluid: at a concave edge each face runs into the fluid side
        const double bend = d[0] * na[0] + d[1] * na[1] + d[2] * na[2];
        cosMin[id] = std::min<dfloat>(cosMin[id], cn);
        if (d[0] != 0 || d[1] != 0 || d[2] != 0) {
          bendMax[id] = std::max<dfloat>(bendMax[id], bend);
        }
      }
    }
  }
  ogsGatherScatter(cosMin.data(), ogsDfloat, ogsMin, mesh->ogs);
  ogsGatherScatter(bendMax.data(), ogsDfloat, ogsMax, mesh->ogs);

  std::vector<dfloat> mask(3 * fieldOffset);
  o_mask.copyTo(mask.data(), mask.size());

  // edge direction per node (zero where not constrained)
  std::vector<dfloat> edge(3 * Nlocal, 0);
  std::vector<int> kind(Nlocal, 0); // 1 edge, 2 corner
  for (dlong id = 0; id < Nlocal; id++) {
    if (EToBV[id] != ZN || acc[3][id] < 2) {
      continue;
    }
    if (!(cosMin[id] < cosHalf && bendMax[id] < -0.1 * sinHalf)) {
      continue;
    }
    const double cnt = acc[3][id];
    double A[3][3] = {{acc[4][id], acc[5][id], acc[6][id]},
                      {acc[5][id], acc[7][id], acc[8][id]},
                      {acc[6][id], acc[8][id], acc[9][id]}};
    for (auto &row : A) {
      for (auto &a : row) {
        a /= cnt;
      }
    }
    double lam[3], V[3][3];
    symEig3(A, lam, V);
    if (lam[2] > 0.5 * sinHalf * sinHalf) {
      kind[id] = 2;
      mask[id + 0 * fieldOffset] = 0;
      mask[id + 1 * fieldOffset] = 0;
      mask[id + 2 * fieldOffset] = 0;
      continue;
    }
    double na[3];
    avgNormal(id, na);
    double t[3] = {V[0][2], V[1][2], V[2][2]};
    const double tn = t[0] * na[0] + t[1] * na[1] + t[2] * na[2];
    for (int k = 0; k < 3; k++) {
      t[k] -= tn * na[k];
    }
    const double tmag = std::sqrt(t[0] * t[0] + t[1] * t[1] + t[2] * t[2]);
    for (int k = 0; k < 3; k++) {
      edge[3 * id + k] = t[k] / tmag;
    }
    kind[id] = 1;
    // frame (n, t1 = edge, t2): drop the second normal direction
    mask[id + 0 * fieldOffset] = 0;
    mask[id + 2 * fieldOffset] = 0;
  }

  // the face frames at constrained nodes: t1 along the edge, t2 = n x t1
  for (dlong e = 0; e < mesh->Nelements; e++) {
    for (int f = 0; f < mesh->Nfaces; f++) {
      if (EToB[f + e * mesh->Nfaces] != ZN) {
        continue;
      }
      for (int m = 0; m < Nfp; m++) {
        const dlong sid = e * mesh->Nfaces * Nfp + f * Nfp + m;
        const dlong id = vmapM[sid];
        if (kind[id] != 1) {
          continue;
        }
        const double nx = sgeo[sid * Nsgeo + NXAVGID], ny = sgeo[sid * Nsgeo + NYAVGID],
                     nz = sgeo[sid * Nsgeo + NZAVGID];
        const double t1x = edge[3 * id + 0], t1y = edge[3 * id + 1], t1z = edge[3 * id + 2];
        double t2x = ny * t1z - nz * t1y, t2y = nz * t1x - nx * t1z, t2z = nx * t1y - ny * t1x;
        const double inv = 1 / std::sqrt(t2x * t2x + t2y * t2y + t2z * t2z);
        sgeo[sid * Nsgeo + T1XID] = t1x;
        sgeo[sid * Nsgeo + T1YID] = t1y;
        sgeo[sid * Nsgeo + T1ZID] = t1z;
        sgeo[sid * Nsgeo + T2XID] = t2x * inv;
        sgeo[sid * Nsgeo + T2YID] = t2y * inv;
        sgeo[sid * Nsgeo + T2ZID] = t2z * inv;
      }
    }
  }

  mesh->o_sgeo.copyFrom(sgeo.data());
  o_mask.copyFrom(mask.data(), mask.size());

  // count unique nodes (gather-scatter weight)
  std::vector<dfloat> one(Nlocal, 1);
  ogsGatherScatter(one.data(), ogsDfloat, ogsAdd, mesh->ogs);
  double cnt[2] = {0, 0};
  for (dlong id = 0; id < Nlocal; id++) {
    if (kind[id]) {
      cnt[kind[id] - 1] += 1 / one[id];
    }
  }
  MPI_Allreduce(MPI_IN_PLACE, cnt, 2, MPI_DOUBLE, MPI_SUM, platform->comm.mpiComm());
  if (platform->comm.mpiRank() == 0) {
    printf("zero normal: %.0f concave edge nodes (velocity along the edge), %.0f corner nodes (zero), "
           "feature angle %g deg\n",
           cnt[0], cnt[1], angle);
  }
}

occa::memory mesh_t::createZeroNormalMask(dlong fieldOffset,
                                          const occa::memory &o_EToB)
{
  std::vector<int> EToB(o_EToB.size());
  o_EToB.copyTo(EToB.data());
  const auto EToBV = createEToBV(this, EToB);

  auto o_EToBV = platform->deviceMemoryPool.reserve<int>(EToBV.size());
  o_EToBV.copyFrom(EToBV.data());

  // init with local mask (0,1,1) on ZERO_NORMAL points
  auto o_mask = platform->device.malloc<dfloat>(fieldOffset * dim);
  auto initializeZeroNormalMaskKernel = platform->kernelRequests.load("mesh-initializeZeroNormalMask");   
  initializeZeroNormalMaskKernel(Nlocal, fieldOffset, o_EToBV, o_mask);
  oogs::startFinish(o_mask, dim, fieldOffset, ogsDfloat, ogsMin, oogs);

  // normal xyz + count
  occa::memory o_avgNormal =
      platform->deviceMemoryPool.reserve<dfloat>((dim + 1) * fieldOffset);

  auto averageNormalBcTypeKernel = platform->kernelRequests.load("mesh-averageNormalBcType");   
  averageNormalBcTypeKernel(Nelements,
                            fieldOffset,
                            static_cast<int>(ellipticBcType::ZERO_NORMAL),
                            o_sgeo,
                            o_vmapM,
                            o_EToB,
                            o_avgNormal);

  oogs::startFinish(o_avgNormal, dim + 1, fieldOffset, ogsDfloat, ogsAdd, oogs);

  // overwrite normal and tangential for ZERO_NORMAL points
  auto setAvgNormalKernel = platform->kernelRequests.load("mesh-setAvgNormal");
  setAvgNormalKernel(Nelements,
                    fieldOffset,
                    o_vmapM,
                    o_EToB,
                    o_avgNormal,
                    o_sgeo);

  constrainConcaveEdges(this, fieldOffset, EToB, EToBV, o_mask);

  return o_mask;
}
