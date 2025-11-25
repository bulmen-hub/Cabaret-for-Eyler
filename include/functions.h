#ifndef FUNCTIONS_H
#define FUNCTIONS_H

#include "cabaret.h"
#include <cmath>

const int T = 100;

const int L = 10;

// Количество ячеек
const size_t cnt_xy = 75;

const double rho_0 = 1;

double start_u(const std::pair<double, double> pos) {
    double x = pos.first;
    double y = pos.second;
    const double x_0 = 5 + L / cnt_xy;
    const double y_0 = 5 + L / cnt_xy;
    return - (y - y_0) * std::exp(-2 * ((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)));
    // return - (y - 5);
    // return x;
}

double start_v(const std::pair<double, double> pos) {
    double x = pos.first;
    double y = pos.second;
    const double x_0 = 5 + L / cnt_xy;
    const double y_0 = 5 + L / cnt_xy;
    return (x - x_0) * std::exp(-2 * ((x - x_0) * (x - x_0) + (y - y_0) * (y - y_0)));
    return 0;
    // return y;
}

double Cabaret::border_func_u(const std::pair<double, double> pos) {
    if (mode == STATIC) {           // Условия непротекания
        return 0;
    } else if (mode == PERIODIC) {  // Условия перидоичности
        double x = pos.first;
        double y = pos.second;
        
        // Корректировка координат с учётом периодичности
        x = fmod(x, L);
        y = fmod(y, L);
        if (x < 0) x += L;
        if (y < 0) y += L;
        
        return start_u({x, y});
    }
    return 0;
}

double Cabaret::border_func_v(const std::pair<double, double> pos) {
    if (mode == STATIC) {           // Условия непротекания
        return 0;
    } else if (mode == PERIODIC) {  // Условия перидоичности
        double x = pos.first;
        double y = pos.second;
        
        // Корректировка координат с учётом периодичности
        x = fmod(x, L);
        y = fmod(y, L);
        if (x < 0) x += L;
        if (y < 0) y += L;
        
        return start_v({x, y});
    }
    return 0;
}

double Cabaret::border_func_p(const std::pair<double, double> pos) {
    return 0;
}

#endif