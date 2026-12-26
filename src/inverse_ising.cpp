#include "inverse_ising.hpp"
#include <cmath>
#include <complex>
#include <limits>

namespace inv_ising {

namespace {
using Complex = std::complex<double>;
}

Observables ExactChain2::measure(const ModelParams& p) {
    // 2-qubit Hamiltonian H = -J * Z0 Z1 - h * (X0 + X1)
    Eigen::Matrix4cd H = Eigen::Matrix4cd::Zero();

    Eigen::Matrix2cd I = Eigen::Matrix2cd::Identity();
    Eigen::Matrix2cd X;
    X << 0, 1, 1, 0;
    Eigen::Matrix2cd Z;
    Z << 1, 0, 0, -1;

    auto kron = [](const Eigen::Matrix2cd& A, const Eigen::Matrix2cd& B) {
        Eigen::Matrix4cd out;
        for (int i = 0; i < 2; ++i)
            for (int j = 0; j < 2; ++j)
                out.block<2, 2>(2 * i, 2 * j) = A(i, j) * B;
        return out;
    };

    H = -p.J * kron(Z, Z) - p.h * (kron(X, I) + kron(I, X));

    // Thermal-like / imaginary-time-inspired state rho ~ exp(-beta * H) with beta = 1.0
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix4cd> solver(H);
    Eigen::Vector4cd evals = solver.eigenvalues().cast<Complex>();
    Eigen::Matrix4cd exp_diag = Eigen::Matrix4cd::Zero();
    for (int i = 0; i < 4; ++i) {
        exp_diag(i, i) = std::exp(-evals(i).real());
    }
    Eigen::Matrix4cd rho = solver.eigenvectors() * exp_diag * solver.eigenvectors().adjoint();
    rho /= rho.trace();

    // Simple dephasing channel on off-diagonal entries: (1 - gamma) on rho + gamma * diag(rho)
    double g = std::clamp(p.gamma, 0.0, 0.99);
    Eigen::Matrix4cd diag_rho = rho.diagonal().asDiagonal();
    rho = (1.0 - g) * rho + g * diag_rho;

    Eigen::Matrix4cd Z0 = kron(Z, I);
    Eigen::Matrix4cd X0 = kron(X, I);
    Eigen::Matrix4cd ZZ01 = kron(Z, Z);

    Observables obs;
    obs.z0 = (rho * Z0).trace().real();
    obs.x0 = (rho * X0).trace().real();
    obs.zz01 = (rho * ZZ01).trace().real();
    return obs;
}

double ExactChain2::loss_mse(const ModelParams& pred, const Observables& target, double gamma_pred) {
    ModelParams p = pred;
    p.gamma = gamma_pred;
    Observables m = measure(p);
    double dz = m.z0 - target.z0;
    double dx = m.x0 - target.x0;
    double dzz = m.zz01 - target.zz01;
    return (dz * dz + dx * dx + dzz * dzz) / 3.0;
}

ModelParams ExactChain2::fit_grid(const Observables& target, double gamma_assumed,
                                  int n_grid, double j_max, double h_max) {
    ModelParams best{0.0, 0.0, gamma_assumed};
    double best_loss = std::numeric_limits<double>::infinity();

    for (int i = 0; i < n_grid; ++i) {
        double J = (n_grid == 1) ? 0.0 : (j_max * i) / (n_grid - 1);
        for (int k = 0; k < n_grid; ++k) {
            double h = (n_grid == 1) ? 0.0 : (h_max * k) / (n_grid - 1);
            ModelParams cand{J, h, gamma_assumed};
            double l = loss_mse(cand, target, gamma_assumed);
            if (l < best_loss) {
                best_loss = l;
                best = cand;
            }
        }
    }
    return best;
}

} // namespace inv_ising