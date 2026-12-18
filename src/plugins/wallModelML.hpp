#if !defined(nekrs_wallmodelml_hpp_)
#define nekrs_wallmodelml_hpp_

// ML wall model in the SOD2D data layout; .par keys and case set-up in examples/turbChannel_mlwm/README.md

#include "nrs.hpp"
#include <string>
#include <vector>

namespace wallModelML
{
constexpr int contractVersion = 1;
constexpr int inputsPerPoint = 7;
constexpr int colVel = 0;
constexpr int colGradP = 3;
constexpr int colUtauR = 6;
constexpr int numOutputs = 3;
constexpr int numInferOutputs = 1;
// Static per-wall-node columns: wall xyz, n, t1, t2, then y_k (K columns)
constexpr int numStaticFixedCols = 12;

struct config_t {
  std::string mode = "none";
  std::vector<int> bIDs = {1};
  dfloat witnessDist = 0.1;
  int numOffwallPoints = 1;
  std::string sampleField = "instantaneous";
  dfloat periodWalave = 1.0;
  bool projectNormal = false;
  int leapWitSave = 10;
  int inferStride = 1;
  std::string inferenceBackend = "smartredis";
  std::string inferDtype = "float32";
  bool smartredisTransfer = true;
  bool witnessSave = false;
  std::string witnessFile = "wm_witness.h5";
  bool continueWitness = false;
  int witnessFlush = 10;
  std::string witnessDtype = "float32";
  bool costTimers = false; // infer mode: print per-step cost of each wall-model stage at the last step
  int costSkip = 100; // steps not timed at the start
};

void buildKernel(occa::properties kernelInfo); // autoloaded by the UDF (pluginTable in udf.cpp)
void setup(nrs_t *nrs);
// Call at the end of every UDF_ExecuteStep: walave filter, training samples or inference and BC update
void executeStep(nrs_t *nrs, dfloat time, int tstep);
// Call once after the last step (tells the witness sink the run is over)
void finalize(nrs_t *nrs);

// Building blocks used by executeStep, exposed for custom udf workflows
void updateWalave(nrs_t *nrs);
void sampleInputs(nrs_t *nrs);
void sampleTarget(nrs_t *nrs);
void applyWallShear(nrs_t *nrs, const std::vector<dfloat> &utau);

dfloat reichardtUtau(dfloat Us, dfloat y, dfloat nu);

const config_t &config();
int numPoints();                // local wall nodes (rows)
int numInputs();                // 7 * K
dfloat nu();
const std::vector<dfloat> &inputs();   // numPoints x numInputs, row major
const std::vector<dfloat> &outputs();  // numPoints x numOutputs, row major
const std::vector<dfloat> &staticData(); // numPoints x numStaticCols
const std::vector<dlong> &wallVolumeIndex(); // volume node index of each row
// Device volume field with tau_w . t1 at the wall nodes (0 elsewhere), updated at every inference step
occa::memory o_wallShearT1();
int numStaticCols();
} // namespace wallModelML

#endif
