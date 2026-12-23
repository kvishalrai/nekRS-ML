// The SGS model lives in include/sgsModel.hpp; this only gives nekRS a library to link.
extern "C" const char *nekrs_sgsModel_version()
{
  return "1.0";
}
