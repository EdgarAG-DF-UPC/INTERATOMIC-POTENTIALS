#pragma once

// Equivalent als blocs COMMON/PARAMS/, PARAM1, PARAM2 y PARAM3
struct TTSParams {
    int k = 1; // Índex 1, 2 o 3 (igual que a Fortran)

    // PARAM1 (tamaño 3: índexs 0, 1, 2)
    double a1[3]{};
    double a2[3]{};
    double a3[3]{};
    double alpha[3]{};

    // PARAM2
    double gamma[3]{};
    double lambda[3]{};
    double A[3]{};
    double b[3]{};
    double c[3][11]{}; // 11 elements: de c_6 a c_16 (índex 0 és c_6, índex 10 és c_16)

    // PARAM3
    double Z_A = 0.0;
    double Z_B = 0.0;
    double R_e = 1.0;
    double D_e = 0.0;
};

// Instància global accesible des de qualsevol arxiu que inclogui TTS.hpp
extern TTSParams tts_params;

// Funcions principals del mòdul
double UTTS(double r);
double dUTTS(double r);
double UTTS_short(double x, double a1, double a2, double a3, double alpha);
double UTTS_long(double x, double alpha, double lambda, double gamma, double b, double A, const double* c);
double DUTTS_short(double x, double a1, double a2, double a3, double alpha);
double DUTTS_long(double x, double alpha, double lambda, double gamma, double b, double A, const double* c);
