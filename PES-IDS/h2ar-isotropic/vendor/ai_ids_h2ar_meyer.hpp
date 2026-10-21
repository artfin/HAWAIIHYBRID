#pragma once

#include "ai_ids.hpp"

#include <iostream>
#include <cassert>
#include <cmath>
#include <vector>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_result.h>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>

#include <Eigen/Dense>

class AI_IDS_h2_ar_meyer : AI_IDS 
{
public:
    AI_IDS_h2_ar_meyer() = default;
    ~AI_IDS_h2_ar_meyer() = default;
    
    void init();
    Eigen::Vector3d dipole_vector(std::vector<double> const& q) override; 

    // components of dipole: {0, 1}, {2, 1}, {2, 3}, {4, 5}
    Eigen::Vector3d dipole_vector_01(std::vector<double> const& q);
    Eigen::Vector3d dipole_vector_21(std::vector<double> const& q);
    Eigen::Vector3d dipole_vector_23(std::vector<double> const& q);

private:
    std::vector<double> LegP, LegP1;
	
    constexpr size_t index(const int l, const int m);
    
    const size_t lmax_bond = 5;
    const size_t lmax_h2 = 4;
    
    gsl_sf_legendre_t norm = GSL_SF_LEGENDRE_NONE;
    static constexpr double csphase = -1; // to include Condon-Shortley phase

    bool IDS_INITIALIZED = false;
};
