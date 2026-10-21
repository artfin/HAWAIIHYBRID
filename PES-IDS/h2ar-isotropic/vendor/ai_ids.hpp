#pragma once
/* Base-class interface used by the imported Meyer dipole implementation. */
#include <vector>
#include <Eigen/Dense>
class AI_IDS {
public:
    virtual ~AI_IDS()=default;
    virtual Eigen::Vector3d dipole_vector(std::vector<double> const&)=0;
};
