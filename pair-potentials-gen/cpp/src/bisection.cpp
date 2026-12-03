#include "bisection.hpp"
#include <iostream>
#include <cmath>

void bisection(std::function<double(double)> funcio, double AA, double BB, double eps, double& arrel) {
    int niter = 0;
    int nmax = 10000;
    double dif = 0.0;
    double fA = funcio(AA);
    double fB = funcio(BB);
    double A = AA;
    double B = BB;
    double C = 0.0;

    for (int i = 1; i <= nmax; ++i) {
        dif = std::abs(B - A);
        if (fA * fB < 0.0) {
            C = 0.5 * (A + B);
            double fC = funcio(C);
            if ((fC == 0.0) || (dif < eps)) {
                niter = i;
                arrel = C;
                break;
            } else if (fC * fA < 0.0) {
                B = C;
                fB = fC;
            } else if (fC * fB < 0.0) {
                A = C;
                fA = fC;
            }
        }
    }
    std::cout << "Ha convergit en " << niter << " iteracions\n";
}
