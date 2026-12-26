#pragma once
#include <Eigen/Dense>
#include <vector>

namespace inv_ising {

struct ModelParams {
    double J = 1.0;
    double h = 0.5;
    double gamma = 0.0; // dephasing / damping strength in [0, 1)
};

struct Observables {
    double z0 = 0.0;
    double x0 = 0.0;
    double zz01 = 0.0;
};

class ExactChain2 {
public:
    static Observables measure(const ModelParams& p);
    static double loss_mse(const ModelParams& pred, const Observables& target, double gamma_pred);
    static ModelParams fit_grid(const Observables& target, double gamma_assumed,
                                int n_grid = 41, double j_max = 2.0, double h_max = 2.0);
};

} // namespace inv_ising