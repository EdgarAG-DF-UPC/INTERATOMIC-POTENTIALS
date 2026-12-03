#include <iostream>
#include "SBMILL.hpp"
#include <cmath>

// Definició en memòria dels paràmetres globals
SBMILL_PARAMS sbmill_params;

double V_Sladek(double r){
    double Re = sbmill_params.a;
    double De = sbmill_params.h;
    double a[9]{0., // Dummy, per a poder indexar com a Fortran.
                sbmill_params.b,
                sbmill_params.c,
                sbmill_params.d,
                sbmill_params.e,
                sbmill_params.f,
                sbmill_params.g,
                sbmill_params.i,
                sbmill_params.j};
    double x = (r-Re)/Re;
    double V = 1. ;
    for (int k = 1; k <= 8; ++k) {
        V += a[k]*std::pow(x,static_cast<double>(k));
    };
    V *= -De*std::exp(-a[1]*x) ;
    return V ;
};

double dV_Sladek(double r){
    double Re = sbmill_params.a;
    double De = sbmill_params.h;
    double a[9]{0., // Dummy, per a poder indexar com a Fortran.
                sbmill_params.b,
                sbmill_params.c,
                sbmill_params.d,
                sbmill_params.e,
                sbmill_params.f,
                sbmill_params.g,
                sbmill_params.i,
                sbmill_params.j};
    double x = (r-Re)/Re;
    double sumk = 0. ;
    for (int k = 1; k <= 8; ++k) {
        double dble_k = static_cast<double>(k) ;
        sumk +=  (a[1]*x - dble_k)*a[k] * std::pow(x,k-1); // a[k]*std::pow(x,static_cast<double>(k));
    };
    return De * std::exp(-a[1]*x) * (a[1] + sumk) ;
};