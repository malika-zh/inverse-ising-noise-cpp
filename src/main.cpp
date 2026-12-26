#include "inverse_ising.hpp"
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <random>

int main() {
    inv_ising::ModelParams truth{1.15, 0.65, 0.15};
    inv_ising::Observables clean = inv_ising::ExactChain2::measure(truth);

    std::ofstream csv("results/inverse_scan.csv");
    csv << "noise_sigma,gamma_assumed,j_hat,h_hat,j_err,h_err,mse,runtime_ms\n";

    std::mt19937 rng(42);
    std::vector<double> sigmas = {0.0, 0.02, 0.05, 0.10, 0.20};
    std::vector<double> gammas_assumed = {0.15, 0.0}; // matched vs mismatched noise model

    std::cout << "[Inverse Ising Recovery]\n";
    for (double g_ass : gammas_assumed) {
        for (double sigma : sigmas) {
            std::normal_distribution<double> dist(0.0, sigma);
            inv_ising::Observables noisy{
                clean.z0 + dist(rng),
                clean.x0 + dist(rng),
                clean.zz01 + dist(rng)
            };

            auto t0 = std::chrono::high_resolution_clock::now();
            inv_ising::ModelParams hat = inv_ising::ExactChain2::fit_grid(noisy, g_ass, 41, 2.2, 2.2);
            auto t1 = std::chrono::high_resolution_clock::now();
            double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();

            double j_err = std::abs(hat.J - truth.J);
            double h_err = std::abs(hat.h - truth.h);
            double mse = inv_ising::ExactChain2::loss_mse(hat, noisy, g_ass);

            csv << sigma << "," << g_ass << "," << hat.J << "," << hat.h << ","
                << j_err << "," << h_err << "," << mse << "," << ms << "\n";

            std::cout << "  gamma_ass=" << std::fixed << std::setprecision(2) << g_ass
                      << " | sigma=" << sigma
                      << " | (J,h)=(" << hat.J << "," << hat.h << ")"
                      << " | err=(" << j_err << "," << h_err << ")"
                      << " | mse=" << std::scientific << std::setprecision(2) << mse << "\n";
        }
    }
    csv.close();
    return 0;
}