#pragma once

struct SBMILL_PARAMS
{
    /* Paràmetres */
    double a = 4.6874;
    double b = 5.4114;
    double c = -20.7496;
    double d = 56.2663;
    double e = -95.6327;
    double f = 112.157;
    double g = -77.8808;
    double h = 39.4116;
    double i = 28.2574;
    double j = -3.7882;
};

// Instància global accesible des de qualsevol arxiu que inclogui SBMILL.hpp
extern SBMILL_PARAMS sbmill_params;

// Funcions principals del mòdul
double V_Sladek(double r);
double dV_Sladek(double r);