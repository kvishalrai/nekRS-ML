// The wall model lives in include/wallModel.hpp; this only gives nekRS a library to link.
extern "C" const char *nekrs_wallModel_version()
{
  return "1.0";
}
