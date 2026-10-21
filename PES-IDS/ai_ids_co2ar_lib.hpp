#ifndef AI_IDS_CO2AR_LIB_HPP_
#define AI_IDS_CO2AR_LIB_HPP_

extern "C" {
    // Driver ABI; the default preserves standalone C++ calls without arguments.
    void dipole_init(bool log = true);
    void dipole_lab(double *q, double diplab[3]);
}

#endif // AI_IDS_CO2AR_LIB_HPP_
