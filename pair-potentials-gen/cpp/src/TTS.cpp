#include <iostream>
#include "TTS.hpp"
#include <cmath>

// Definició en memòria dels paràmetres globals
TTSParams tts_params;

// Declaració de les funcions auxiliars:

// Terme de curt abast:
double UTTS_short(double x, double a1, double a2, double a3, double alpha) {
    double x_2 = x * x;
    double x_3 = x_2 * x;
    return (1.0 / x) * (1.0 + a1 * x + a2 * x_2 + a3 * x_3) * std::exp(-alpha * x);
}

double DUTTS_short(double x, double a1, double a2, double a3, double alpha) {
    double x_2 = x * x;
    return -UTTS_short(x, a1, a2, a3, alpha) * (1.0 / x + alpha) + 
           (1.0 / x) * (a1 + 2.0 * a2 * x + 3.0 * a3 * x_2) * std::exp(-alpha * x);
}

// Terme de llarg abast:
double UTTS_long(double x, double alpha, double lambda, double gamma, double b, double A, const double* c) {
    double sumn = 0.0;
    double bx = b * x;
    double exp_bx = std::exp(-bx);

    for (int n = 3; n <= 8; ++n) {
        double sumk = 1.0;
        // double fact_k = 1.0;
        double term_k = 1.0; // Acumula (b*x)^k / k!
        
        for (int k = 1; k <= 2 * n; ++k) {
            double dble_k = static_cast<double>(k);
            // fact_k *= dble_k; // static_cast<double>(k) converteix k a double float
            // sumk += std::pow(bx, dble_k) / fact_k;
            term_k *= bx / dble_k;
            sumk += term_k;
        }
        
        // c(2*n) en Fortran (6..16) equival a c[2*n - 6] en C++ (0..10)
        double c_2n = c[2 * n - 6];
        double x_2n = std::pow(x, 2 * n);
        
        sumn += (1.0 - exp_bx * sumk) * c_2n / x_2n;
    }

    double U_vdw = A * std::pow(x, gamma) * std::exp(-lambda * x) - sumn;
    return (1.0 - std::exp(-alpha * x)) * U_vdw;
}

double DUTTS_long(double x, double alpha, double lambda, double gamma, double b, double A, const double* c) {
    double sumn = 0.0;
    double sumn_1 = 0.0;
    double sumn_2 = 0.0;
    double sumn_3 = 0.0;

    double bx = b * x;
    double exp_bx = std::exp(-bx);

    for (int n = 3; n <= 8; ++n) {
        double sumk = 1.0;
        double sumk_0 = 0.0;
        // double fact_k = 1.0; 
        double term_k = 1.0; // Acumula (b*x)^k / k!
        
        for (int k = 1; k <= 2 * n; ++k) {
            double dble_k = static_cast<double>(k);
            // fact_k *= dble_k;
            // sumk += std::pow(bx, dble_k) / fact_k;
            // sumk_0 += std::pow(bx, dble_k) / fact_k / x * dble_k;
            term_k *= bx / dble_k;
            sumk += term_k;
            sumk_0 += term_k / x * dble_k;
        }

        double c_2n = c[2 * n - 6];
        double x_2n = std::pow(x, 2 * n);
        double x_2n1 = x_2n * x; // x^(2*n + 1)

        sumn   += (1.0 - exp_bx * sumk) * c_2n / x_2n;
        sumn_1 -= (1.0 - exp_bx * sumk) * c_2n / x_2n1 * (2.0 * n);
        sumn_2 += b * exp_bx * sumk * c_2n / x_2n;
        sumn_3 -= exp_bx * sumk_0 * c_2n / x_2n;
    }

    double x_gamma = std::pow(x, gamma);
    double exp_lx = std::exp(-lambda * x);

    double U_vdw = A * x_gamma * exp_lx - sumn;
    double D_U_vdw_0 = A * exp_lx * x_gamma * (gamma / x - lambda);
    double D_U_vdw_1 = sumn_1 + sumn_2 + sumn_3;
    double D_U_vdw = D_U_vdw_0 - D_U_vdw_1;

    double exp_ax = std::exp(-alpha * x);
    return (1.0 - exp_ax) * D_U_vdw + alpha * exp_ax * U_vdw;
}



// Funció principal:
double UTTS(double r) {
    // Ajust d'índex Fortran (1..3) a C++ (0..2)
    int idx = tts_params.k - 1; 
    
    double r0 = r / 0.5291772;
    double x = r0 / tts_params.R_e;

    double term_short = (tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * 
                        UTTS_short(x, tts_params.a1[idx], tts_params.a2[idx], tts_params.a3[idx], tts_params.alpha[idx]);

    double term_long = tts_params.D_e * 
                       UTTS_long(x, tts_params.alpha[idx], tts_params.lambda[idx], tts_params.gamma[idx], 
                                 tts_params.b[idx], tts_params.A[idx], tts_params.c[idx]);

    return term_short + term_long;
}

double dUTTS(double r) {
    int idx = tts_params.k - 1;
    
    double r0 = r / 0.5291772;
    double x = r0 / tts_params.R_e;

    double term_short = (tts_params.Z_A * tts_params.Z_B / tts_params.R_e) * 
                        DUTTS_short(x, tts_params.a1[idx], tts_params.a2[idx], tts_params.a3[idx], tts_params.alpha[idx]);

    double term_long = tts_params.D_e * 
                       DUTTS_long(x, tts_params.alpha[idx], tts_params.lambda[idx], tts_params.gamma[idx], 
                                  tts_params.b[idx], tts_params.A[idx], tts_params.c[idx]);

    return term_short + term_long;
}
