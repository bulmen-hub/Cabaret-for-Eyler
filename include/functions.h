#ifndef FUNCTIONS_H
#define FUNCTIONS_H

#include <cstddef>
#include <utility>
#include <cmath>

// Время моделирования
constexpr double T = 100.0;

// Область [x_min, x_max] x [y_min, y_max]
constexpr double X_MIN = 0.0;
constexpr double X_MAX = 10.0;
constexpr double Y_MIN = 0.0;
constexpr double Y_MAX = 10.0;

// Число ячеек по каждой координате
constexpr std::size_t NX = 75;
constexpr std::size_t NY = 75;

constexpr std::size_t cnt_xy = NX; // для совместимости

// Плотность
constexpr double RHO_0 = 1.0;

// ==== Начальные условия ====
// pos.first  = x
// pos.second = y

inline double start_u(const std::pair<double, double>& pos)
{
    const double x = pos.first;
    const double y = pos.second;
    const double x_0 = 5 + X_MAX / cnt_xy;
    const double y_0 = 5 + Y_MAX / cnt_xy;
    return - (y - y_0) * std::exp(-2 * ((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)));
    
    // return 0.0;
}

inline double start_v(const std::pair<double, double>& pos)
{
    const double x = pos.first;
    const double y = pos.second;
    const double x_0 = 5 + X_MAX / cnt_xy;
    const double y_0 = 5 + Y_MAX / cnt_xy;
    return (x - x_0) * std::exp(-2 * ((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)));

    // return 0.0;
}

#endif // FUNCTIONS_H