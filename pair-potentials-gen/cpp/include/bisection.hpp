#pragma once // Evita que el archivo se incluya dos veces por error
#include <functional>

void bisection(std::function<double(double)> funcio, double AA, double BB, double eps, double& arrel);
