#include "../include/cabaret.h"
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <cassert>
#include "../include/debug.h"
// #include <omp.h>

Cabaret::Cabaret(
    int L, 
    size_t sz_xy,
    std::vector<Side<std::pair<double, double>>>& xy_grid,
    double (*start_u)(const std::pair<double, double>),
    double (*start_v)(const std::pair<double, double>),
    double rho_0,
    border_mode md) :

    cnt_xy(sz_xy),
    h_xy(static_cast<double>(L) / sz_xy),
    rho(rho_0),
    grid_xy(xy_grid),
    layer_u_current(cnt_xy, Side<double>(cnt_xy)),  
    layer_u_half(cnt_xy, Side<double>(cnt_xy)),
    layer_u_next(cnt_xy, Side<double>(cnt_xy)),
    layer_v_current(cnt_xy, Side<double>(cnt_xy)),
    layer_v_half(cnt_xy, Side<double>(cnt_xy)),
    layer_v_next(cnt_xy, Side<double>(cnt_xy)),
    layer_p_cons(cnt_xy, Side<double>(cnt_xy)),
    layer_p_stream(cnt_xy, Side<double>(cnt_xy)),
    mode(md)
{
    grid_t.push_back(cur_t);

    auto border_u = [this](const std::pair<double,double>& p) { return this->border_func_u(p); };
    auto border_v = [this](const std::pair<double,double>& p) { return this->border_func_v(p); };

    auto init_cell = [&](size_t y, size_t x, auto& cell, auto func, auto border) {
        cell.L_x() = (x == 0)        ? border(grid_xy[y][x].L_x()) : func(grid_xy[y][x].L_x());
        cell.R_x() = (x == cnt_xy-1) ? border(grid_xy[y][x].R_x()) : func(grid_xy[y][x].R_x());
        cell.C()   = func(grid_xy[y][x].C());
        cell.L_y() = (y == 0)        ? border(grid_xy[y][x].L_y()) : func(grid_xy[y][x].L_y());
        cell.R_y() = (y == cnt_xy-1) ? border(grid_xy[y][x].R_y()) : func(grid_xy[y][x].R_y());
    };

    // #pragma omp parallel for
    for (size_t i = 0; i < cnt_xy; i++) {
        init_cell(i, 0, layer_u_current[i][0], start_u, border_u);
        init_cell(i, 0, layer_v_current[i][0], start_v, border_v);
        init_cell(i, cnt_xy-1, layer_u_current[i][cnt_xy-1], start_u, border_u);
        init_cell(i, cnt_xy-1, layer_v_current[i][cnt_xy-1], start_v, border_v);
        init_cell(0, i, layer_u_current[0][i], start_u, border_u);
        init_cell(0, i, layer_v_current[0][i], start_v, border_v);
        init_cell(cnt_xy-1, i, layer_u_current[cnt_xy-1][i], start_u, border_u);
        init_cell(cnt_xy-1, i, layer_v_current[cnt_xy-1][i], start_v, border_v);
    }
    
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 1; i_y < cnt_xy-1; i_y++) {
        for (size_t i_x = 1; i_x < cnt_xy-1; i_x++) {
            init_cell(i_y, i_x, layer_u_current[i_y][i_x], start_u, border_u);
            init_cell(i_y, i_x, layer_v_current[i_y][i_x], start_v, border_v);
        }
    }
}


//
// Не учитывает граничные условия
//
void Cabaret::gaussSeidel(std::vector<Side<double>>& coeff, std::vector<Side<double>>& P, std::vector<Side<double>>& RHS) {
    double residual = 0.0;
    size_t iteration = 0;
    const double epsilon = 1e-6;
    const size_t max_iterations = 100000;
    
    // на всякий случай проверить на простом случае
    do {
        residual = 0.0;
        for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
            for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
                double old_value = P[i_y][i_x].C();
                double sum = 0.0;

                // Коэффициенты
                double C = coeff[i_y][i_x].C();
                double L_val = coeff[i_y][i_x].L_x();
                double R_val = coeff[i_y][i_x].R_x();
                double B_val = coeff[i_y][i_x].L_y();
                double T_val = coeff[i_y][i_x].R_y();

                // Определение индексов соседей с учётом периодичности
                size_t left_x   = (i_x == 0)        ? cnt_xy - 1 : i_x - 1;
                size_t right_x  = (i_x == cnt_xy-1) ? 0          : i_x + 1;
                size_t bottom_y = (i_y == 0)        ? cnt_xy - 1 : i_y - 1;
                size_t top_y    = (i_y == cnt_xy-1) ? 0          : i_y + 1;

                // Всегда добавляем всех соседей (периодичность уже учтена в индексах)
                sum += L_val * P[i_y][left_x].C();
                sum += R_val * P[i_y][right_x].C();
                sum += B_val * P[bottom_y][i_x].C();
                sum += T_val * P[top_y][i_x].C();

                // Обновление значения давления
                P[i_y][i_x].C() = (RHS[i_y][i_x].C() - sum) / C;
                residual += std::pow(P[i_y][i_x].C() - old_value, 2);
            }
        }
        residual = std::sqrt(residual / (cnt_xy * cnt_xy));
        iteration++;
    } while (residual > epsilon && iteration < max_iterations);
    // std::cout << "Seidel iterations: " << iteration << std::endl;
};


//
// Не учитывает граничные условия
//
void Cabaret::conjugateGradient(std::vector<Side<double>>& coeff, std::vector<Side<double>>& P, std::vector<Side<double>>& RHS) {
    const double epsilon = 1e-10;
    const size_t max_iterations = 100000;
    
    // Вспомогательные векторы
    std::vector<Side<double>> r(cnt_xy, Side<double>(cnt_xy));        // невязка
    std::vector<Side<double>> p(cnt_xy, Side<double>(cnt_xy));        // направление
    std::vector<Side<double>> Ap(cnt_xy, Side<double>(cnt_xy));       // A * p
    
    // Вычисление начальной невязки: r0 = RHS - A * P0
    matrixVectorProduct(coeff, P, Ap);
    for (size_t i = 0; i < cnt_xy; i++) {
        for (size_t j = 0; j < cnt_xy; j++) {
            r[i][j].C() = RHS[i][j].C() - Ap[i][j].C();
            p[i][j].C() = r[i][j].C();
        }
    }
    
    double r_norm = norm(r);
    double r_norm_initial = r_norm;
    size_t iteration = 0;
    
    if (r_norm_initial < epsilon) {
        return; // Начальное приближение уже достаточно хорошее
    }
    
    do {
        // Вычисляем A * p
        matrixVectorProduct(coeff, p, Ap);
        
        // Вычисляем alpha
        double pAp = dotProduct(p, Ap);
        if (std::abs(pAp) < 1e-15) {
            break; // Предотвращение деления на ноль
        }
        
        double alpha = dotProduct(r, r) / pAp;
        
        // Обновляем решение и невязку
        for (size_t i = 0; i < cnt_xy; i++) {
            for (size_t j = 0; j < cnt_xy; j++) {
                P[i][j].C() += alpha * p[i][j].C();
                r[i][j].C() -= alpha * Ap[i][j].C();
            }
        }
        
        // Вычисляем beta
        double r_norm_new = norm(r);
        double beta = (r_norm_new * r_norm_new) / (r_norm * r_norm);
        
        // Обновляем направление
        for (size_t i = 0; i < cnt_xy; i++) {
            for (size_t j = 0; j < cnt_xy; j++) {
                p[i][j].C() = r[i][j].C() + beta * p[i][j].C();
            }
        }
        
        r_norm = r_norm_new;
        iteration++;
        
    } while (r_norm > epsilon * r_norm_initial && iteration < max_iterations);
    
    // std::cout << "CG iterations: " << iteration << std::endl;
}



void Cabaret::computeIPhase() {
    /*
        Вычисление промежуточных значений в центре
    */
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            double coeff = h_t_2 / h_xy;
            auto& u_cur = layer_u_current[i_y][i_x];
            auto& v_cur = layer_v_current[i_y][i_x];
            
            layer_u_half[i_y][i_x].C() = u_cur.C() - coeff * (
                (u_cur.R_x() * u_cur.R_x() - u_cur.L_x() * u_cur.L_x()) +
                (u_cur.R_y() * v_cur.R_y() - u_cur.L_y() * v_cur.L_y())
            );
            
            layer_v_half[i_y][i_x].C() = v_cur.C() - coeff * (
                (u_cur.R_x() * v_cur.R_x() - u_cur.L_x() * v_cur.L_x()) +
                (v_cur.R_y() * v_cur.R_y() - v_cur.L_y() * v_cur.L_y())
            );
        }
    }
    if(!isGridSymmetric(layer_u_half, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_half is not symmetric in computeIPhase()" << std::endl;
    }
    if(!isGridSymmetric(layer_v_half, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_v_half is not symmetric in computeIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_half))
        std::cout << "layer_u_half cells wrong in computeIPhase()" << std::endl;
    if(!checkCells(layer_v_half))
        std::cout << "layer_v_half cells wrong in computeIPhase()" << std::endl;

    /*
        Поиск давления
    */

    std::vector<Side<double>> RHS(cnt_xy, Side<double>(cnt_xy));        // Правая часть СЛАУ на давление
    
    //
    // Поиск правой части
    //

    const double factor = -1.0 / (h_t * h_xy);
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            // Производная по x (компонента u)
            double du;
            if (mode == PERIODIC)
                if (i_x == 0)                       du = layer_u_half[i_y][1].C() - layer_u_half[i_y][cnt_xy-1].C();    // Левая граница
                else if (i_x == cnt_xy-1)           du = layer_u_half[i_y][0].C() - layer_u_half[i_y][cnt_xy-2].C();    // Правая граница
                else                                du = layer_u_half[i_y][i_x+1].C() - layer_u_half[i_y][i_x-1].C();   // Внутренние точки

            else
                if (i_x == 0)                       du = layer_u_half[i_y][1].C();                                      // Левая граница
                else if (i_x == cnt_xy - 1)         du = layer_u_half[i_y][cnt_xy-2].C();                               // Правая граница
                else                                du = layer_u_half[i_y][i_x+1].C() - layer_u_half[i_y][i_x-1].C();   // Внутренние точки

            // Производная по y (компонента v)
            double dv;
            if (mode == PERIODIC) 
                if (i_y == 0)                       dv = layer_v_half[1][i_x].C() - layer_v_half[cnt_xy-1][i_x].C();    // Нижняя граница
                else if (i_y == cnt_xy-1)           dv = layer_v_half[0][i_x].C() - layer_v_half[cnt_xy-2][i_x].C();    // Верхняя граница
                else                                dv = layer_v_half[i_y+1][i_x].C() - layer_v_half[i_y-1][i_x].C();   // Внутренние точки

            else
                if (i_y == 0)                       dv = layer_v_half[1][i_x].C();                                      // Нижняя граница
                else if (i_y == cnt_xy - 1)         dv = layer_v_half[cnt_xy-1][i_x].C();                               // Верхняя граница
                else                                dv = layer_v_half[i_y+1][i_x].C() - layer_v_half[i_y-1][i_x].C();   // Внутренние точки

            RHS[i_y][i_x].C() = factor * (du + dv);
        }
    }
    
    //
    // Поиск консервативного давления методом Гаусса-Зейделя
    //

    // Подготовка коэффициентов для пятидиагональной матрицы
    std::vector<Side<double>> coeff(cnt_xy, Side<double>(cnt_xy));
    const double h2_inv = 1.0 / (h_xy * h_xy);

    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            coeff[i_y][i_x].L_x() = h2_inv;
            coeff[i_y][i_x].R_x() = h2_inv;
            coeff[i_y][i_x].C()   = -4.0 * h2_inv;
            coeff[i_y][i_x].L_y() = h2_inv;
            coeff[i_y][i_x].R_y() = h2_inv;
        }
    }

    // Поиск консервативных значений давления
    conjugateGradient(coeff, layer_p_cons, RHS);
    if(!isGridSymmetric(layer_p_cons, SymmetryMode::CONSERVATIVE, 1e-9)) {
        std::cout << "layer_p_cons is not symmetric in computeIPhase()" << std::endl;
    }
    if(!checkCells(layer_p_cons))
        std::cout << "layer_p_cons cells wrong in computeIPhase()" << std::endl;

    //
    // Поиск потоковых значений давления
    //
    auto avg4 = [&](int i1, int j1, int i2, int j2, int i3, int j3, int i4, int j4) {
        double sum = 0.0;
        int count = 0;

        auto add = [&](int i, int j) {
            // Если периодические границы
            if (mode == border_mode::PERIODIC) {
                i = (i + cnt_xy) % cnt_xy;
                j = (j + cnt_xy) % cnt_xy;
                sum += layer_p_cons[i][j].C();
                count++;
            }
            // Если статические
            else {
                if (i >= 0 && i < static_cast<int>(cnt_xy) && j >= 0 && j < static_cast<int>(cnt_xy)) {
                    sum += layer_p_cons[i][j].C();
                    count++;
                }
            }
        };

        add(i1, j1); add(i2, j2); add(i3, j3); add(i4, j4);
        return count ? sum / count : 0.0;
    };

    auto avg2 = [&](int i1, int j1, int i2, int j2) {
        return avg4(i1, j1, i2, j2, -1, -1, -1, -1);
    };

    auto avg1 = [&](int i, int j) {
        return avg4(i, j, -1, -1, -1, -1, -1, -1);
    };

    // Универсальная функция для всех точек сетки
    auto set_pressure = [&](int i, int j) {
        bool left_edge   = (j == 0);
        bool right_edge  = (j == (int) cnt_xy - 1);
        bool bottom_edge = (i == 0);
        bool top_edge    = (i == (int) cnt_xy - 1);

        // индексы соседей
        int im1 = (mode == border_mode::PERIODIC) ? (i - 1 + cnt_xy) % cnt_xy : i - 1;
        int ip1 = (mode == border_mode::PERIODIC) ? (i + 1) % cnt_xy : i + 1;
        int jm1 = (mode == border_mode::PERIODIC) ? (j - 1 + cnt_xy) % cnt_xy : j - 1;
        int jp1 = (mode == border_mode::PERIODIC) ? (j + 1) % cnt_xy : j + 1;

        if (mode == border_mode::PERIODIC) {
            // Периодическая версия
            layer_p_stream[i][j].L_x() = avg4(im1, jm1, i, jm1, im1, j, i, j);
            layer_p_stream[i][j].R_x() = avg4(im1, j, i, j, i, jp1, im1, jp1);
            layer_p_stream[i][j].L_y() = avg4(i, jm1, ip1, jm1, ip1, j, i, j);
            layer_p_stream[i][j].R_y() = avg4(i, j, ip1, j, ip1, jp1, i, jp1);
        } else {
            // Статическая версия
            layer_p_stream[i][j].L_x() = left_edge ?
                (bottom_edge || top_edge ? avg1(i, j) : avg2(i - 1, j, i, j)) :
                avg4(i - 1, j - 1, i, j - 1, i - 1, j, i, j);

            layer_p_stream[i][j].R_x() = right_edge ?
                (bottom_edge || top_edge ? avg1(i, j) : avg2(i - 1, j, i, j)) :
                avg4(i - 1, j, i, j, i - 1, j + 1, i, j + 1);

            layer_p_stream[i][j].L_y() = bottom_edge ?
                (left_edge || right_edge ? avg1(i, j) : avg2(i, j, i + 1, j)) :
                avg4(i, j - 1, i + 1, j - 1, i, j, i + 1, j);

            layer_p_stream[i][j].R_y() = top_edge ?
                (left_edge || right_edge ? avg1(i, j) : avg2(i, j, i, j + 1)) :
                avg4(i, j, i + 1, j, i, j + 1, i + 1, j + 1);
        }
    };

    // Обработка всех точек сетки
    // #pragma omp parallel for collapse(2)
    for (int i = 0; i < static_cast<int>(cnt_xy); i++) {
        for (int j = 0; j < static_cast<int>(cnt_xy); j++) {
            set_pressure(i, j);
        }
    }
    if(!isGridSymmetric(layer_p_stream, SymmetryMode::FLUX, 1e-7)) {
        std::cout << "layer_p_stream is not symmetric in computeIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_half))
        std::cout << "layer_p_stream cells wrong in computeIPhase()" << std::endl;
    
    
    /*
        Вычисление конечных консервативных значений на половинчатом временном слое
    */
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            layer_u_half[i_y][i_x].C() = layer_u_half[i_y][i_x].C() - (h_t_2 / rho) * 
            (
                (layer_p_stream[i_y][i_x].R_x() + layer_p_stream[i_y][i_x].R_y()) -
                (layer_p_stream[i_y][i_x].L_x() + layer_p_stream[i_y][i_x].L_y())
            ) / (h_xy * 2);

            layer_v_half[i_y][i_x].C() = layer_v_half[i_y][i_x].C() - (h_t_2 / rho) * 
            (
                (layer_p_stream[i_y][i_x].R_y() + layer_p_stream[i_y][i_x].L_y()) -
                (layer_p_stream[i_y][i_x].R_x() + layer_p_stream[i_y][i_x].L_x())
            ) / (h_xy * 2);
        }
    }
    if(!isGridSymmetric(layer_u_half, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_half is not symmetric in end of computeIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_half))
        std::cout << "layer_u_half cells wrong in end of computeIPhase()" << std::endl;
    if(!checkCells(layer_v_half))
        std::cout << "layer_v_half cells wrong in end of computeIPhase()" << std::endl;
}



void Cabaret::computeIIPhase() {
    for (size_t i = 0; i < cnt_xy; ++i)
        for (size_t j = 0; j < cnt_xy; ++j) {
            layer_u_next[i][j].L_x() = layer_u_current[i][j].C();
            layer_u_next[i][j].R_x() = layer_u_current[i][j].C();
            layer_u_next[i][j].L_y() = layer_u_current[i][j].C();
            layer_u_next[i][j].R_y() = layer_u_current[i][j].C();

            layer_v_next[i][j].L_x() = layer_v_current[i][j].C();
            layer_v_next[i][j].R_x() = layer_v_current[i][j].C();
            layer_v_next[i][j].L_y() = layer_v_current[i][j].C();
            layer_v_next[i][j].R_y() = layer_v_current[i][j].C();
        }

    /*
        Вычисление промежуточной потоковой скорости
    */

    const size_t n = cnt_xy - 1;
    auto& u_cur  = layer_u_current;
    auto& v_cur  = layer_v_current;
    auto& u_half = layer_u_half;
    auto& v_half = layer_v_half;
    auto& u_next = layer_u_next;
    auto& v_next = layer_v_next;

    auto same_sign = [&](double a, double b) {
        return (a > 0 && b > 0) || (a < 0 && b < 0);
    };

    // Лямбды обработки граней
    auto process_x_face = [&](size_t i, size_t j, bool right) {
        size_t l = right ? j     : j - 1;
        size_t r = right ? j + 1 : j;
        double uL = u_half[i][l].C(), uR = u_half[i][r].C();
        double vL = v_half[i][l].C(), vR = v_half[i][r].C();

        auto& u = u_next[i][j];
        auto& v = v_next[i][j];
        auto& uc = u_cur[i];
        auto& vc = v_cur[i];

        double eps = 1e-9;

        if (right) {
            if (same_sign(uL, uR) && std::abs(uL) > eps && std::abs(uR) > eps) {
                // одинаковые не малые знаки
                if (uL > 0) {
                    u.R_x() = 2*uL - uc[j].L_x();
                    v.R_x() = 2*vL - vc[j].L_x();
                } else {
                    u.R_x() = 2*uR - uc[j+1].R_x();
                    v.R_x() = 2*vR - vc[j+1].R_x();
                }
            } else {
                u.R_x() = 0.5*(uL + uR);
                v.R_x() = 0.5*(vL + vR);
            }
            // if (uL * uR > eps) { // одинаковый знак
            //     if (uL > eps)  { u.R_x() = 2*uL - uc[j].L_x();   v.R_x() = 2*vL - vc[j].L_x(); }
            //     else         { u.R_x() = 2*uR - uc[j+1].R_x(); v.R_x() = 2*vR - vc[j+1].R_x(); }
            // // } else if (uL < -eps && uR > eps) { // assymetry here
            // //                    u.R_x() = 0;                    v.R_x() = v_cur[i][j].L_x();
            // // } else {
            // //     u.R_x() = std::max(std::abs(2*uL - uc[j].L_x()), std::abs(2*uR - uc[j+1].R_x()));
            // //     v.R_x() = std::max(std::abs(2*vL - vc[j].L_x()), std::abs(2*vR - vc[j+1].R_x()));
            // // }
            // } else {
            //     u.R_x() = (uL + uR) * 0.5;
            //     v.R_x() = (vL + vR) * 0.5;
            // }
        } else {
            if (same_sign(uL, uR) && std::abs(uL) > eps && std::abs(uR) > eps) {
                // одинаковые не малые знаки
                if (uL > 0) {
                    u.L_x() = 2*uL - uc[j-1].L_x();
                    v.L_x() = 2*vL - vc[j-1].L_x();
                } else {
                    u.L_x() = 2*uR - uc[j].R_x();
                    v.L_x() = 2*vR - vc[j].R_x();
                }
            } else {
                u.L_x() = 0.5*(uL + uR);
                v.L_x() = 0.5*(vL + vR);
            }
            // if (uL * uR > eps) { // одинаковый знак
            //     if (uL > eps)  { u.L_x() = 2*uL - uc[j-1].L_x(); v.L_x() = 2*vL - vc[j-1].L_x(); }
            //     else         { u.L_x() = 2*uR - uc[j].R_x();   v.L_x() = 2*vR - vc[j].R_x(); }
            // // } else if (uL < -eps && uR > eps) { // assymetry here
            // //                    u.L_x() = 0;                    v.L_x() = v_cur[i][j-1].L_x();
            // // } else {
            // //     u.L_x() = std::max(std::abs(2*uL - uc[j-1].L_x()), std::abs(2*uR - uc[j].R_x()));
            // //     v.L_x() = std::max(std::abs(2*vL - vc[j-1].L_x()), std::abs(2*vR - vc[j].R_x()));
            // // }
            // } else {
            //     u.L_x() = (uL + uR) * 0.5;
            //     v.L_x() = (vL + vR) * 0.5;
            // }
        }
    };

    auto process_y_face = [&](size_t i, size_t j, bool top) {
        size_t b = top ? i     : i - 1;
        size_t t = top ? i + 1 : i;
        double uB = u_half[b][j].C(), uT = u_half[t][j].C();
        double vB = v_half[b][j].C(), vT = v_half[t][j].C();

        auto& u = u_next[i][j];
        auto& v = v_next[i][j];
        auto& uc = u_cur;
        auto& vc = v_cur;

        double eps = 1e-9;

        if (top) {
            if (same_sign(vB, vT) && std::abs(vB) > eps && std::abs(vT) > eps) {
                // одинаковые не малые знаки
                if (vB > 0) {
                    u.R_y() = 2*uB - uc[i][j].L_y();
                    v.R_y() = 2*vB - vc[i][j].L_y();
                } else {
                    u.R_y() = 2*uT - uc[i+1][j].R_y();
                    v.R_y() = 2*vT - vc[i+1][j].R_y();
                }
            } else {
                u.R_y() = 0.5*(uT + uB);
                v.R_y() = 0.5*(vT + vB);
            }
            // if (vB * vT > eps) {
            //     // оставить
            //     if (vB > eps)  { u.R_y() = 2*uB - uc[i][j].L_y();     v.R_y() = 2*vB - vc[i][j].L_y(); }
            //     else           { u.R_y() = 2*uT - uc[i+1][j].R_y();   v.R_y() = 2*vT - vc[i+1][j].R_y(); }
            // // } else if (vB < -eps && vT > eps) { // assymetry here
            // //                    u.R_y() = u_cur[i][j].L_y();         v.R_y() = 0;

            // // } else {
            // //     u.R_y() = std::max(std::abs(2*uB - uc[i][j].L_y()), std::abs(2*uT - uc[i+1][j].R_y()));
            // //     v.R_y() = std::max(std::abs(2*vB - vc[i][j].L_y()), std::abs(2*vT - vc[i+1][j].R_y()));
            // // }
            // // else if vb*vt < -eps
            // // ...
            // } else {
            //     u.R_y() = (uT + uB) * 0.5;
            //     v.R_y() = (vT + vB) * 0.5;
            // }

            // что то по модулю меньше eps
            // else
            // ...

        } else {
            if (same_sign(vB, vT) && std::abs(vB) > eps && std::abs(vT) > eps) {
                // одинаковые не малые знаки
                if (vB > 0) {
                    u.L_y() = 2*uB - uc[i-1][j].L_y();
                    v.L_y() = 2*vB - vc[i-1][j].L_y();
                } else {
                    u.L_y() = 2*uT - uc[i][j].R_y();
                    v.L_y() = 2*vT - vc[i][j].R_y();
                }
            } else {
                u.L_y() = 0.5*(uT + uB);
                v.L_y() = 0.5*(vT + vB);
            }
            // if (vB * vT > eps) {
            //     if (vB > eps)  { u.L_y() = 2*uB - uc[i-1][j].L_y();   v.L_y() = 2*vB - vc[i-1][j].L_y(); }
            //     else           { u.L_y() = 2*uT - uc[i][j].R_y();     v.L_y() = 2*vT - vc[i][j].R_y(); }
            // // } else if (vB < -eps && vT > eps) { // assymetry here
            // //                    u.L_y() = u_cur[i-1][j].R_y();       v.L_y() = 0;
            // // } else if (vB > eps && vT < -eps) { // assymetry here
            // //                    u.L_y() = u_cur[i][j].L_y();         v.L_y() = 0;
            // // } else {
            // //     u.L_y() = std::max(std::abs(2*uB - uc[i-1][j].L_y()), std::abs(2*uT - uc[i][j].R_y()));
            // //     v.L_y() = std::max(std::abs(2*vB - vc[i-1][j].L_y()), std::abs(2*vT - vc[i][j].R_y()));
            // // }
            // } else {
            //     u.L_y() = (uT + uB) * 0.5;
            //     v.L_y() = (vT + vB) * 0.5;
            // }
        }
    };

    // Основной цикл с обработкой границ
    // #pragma omp parallel for collapse(2)
    for (size_t i = 0; i <= n; i++) {
        size_t i_src = (i == 0) ? n - 1 : (i == n ? 1 : i);

        for (size_t j = 0; j <= n; j++) {
            size_t j_src = (j == 0) ? n - 1 : (j == n ? 1 : j);

            // Граничные условия
            if (i == 0 || i == n || j == 0 || j == n) {
                u_next[i][j].L_x() = u_next[i_src][j].R_x();
                u_next[i][j].R_x() = u_next[i_src][j].L_x();
                u_next[i][j].L_y() = u_next[i][j_src].R_y();
                u_next[i][j].R_y() = u_next[i][j_src].L_y();

                v_next[i][j].L_x() = v_next[i_src][j].R_x();
                v_next[i][j].R_x() = v_next[i_src][j].L_x();
                v_next[i][j].L_y() = v_next[i][j_src].R_y();
                v_next[i][j].R_y() = v_next[i][j_src].L_y();
                continue;
            }

            // Основная обработка граней
            if (j > 0) process_x_face(i, j, false);
            if (j < n) process_x_face(i, j, true);
            if (i > 0) process_y_face(i, j, false);
            if (i < n) process_y_face(i, j, true);
        }
    }
    // for (size_t i = 0; i < cnt_xy; ++i) {
    //     for (size_t j = 0; j + 1 < cnt_xy; ++j) {
    //         double avg_ux = 0.5 * (layer_u_next[i][j].R_x() + layer_u_next[i][j+1].L_x());
    //         double avg_vx = 0.5 * (layer_v_next[i][j].R_x() + layer_v_next[i][j+1].L_x());
    //         layer_u_next[i][j].R_x() = layer_u_next[i][j+1].L_x() = avg_ux;
    //         layer_v_next[i][j].R_x() = layer_v_next[i][j+1].L_x() = avg_vx;
    //     }
    // }
    // for (size_t i = 0; i + 1 < cnt_xy; ++i) {
    //     for (size_t j = 0; j < cnt_xy; ++j) {
    //         double avg_uy = 0.5 * (layer_u_next[i][j].R_y() + layer_u_next[i+1][j].L_y());
    //         double avg_vy = 0.5 * (layer_v_next[i][j].R_y() + layer_v_next[i+1][j].L_y());
    //         layer_u_next[i][j].R_y() = layer_u_next[i+1][j].L_y() = avg_uy;
    //         layer_v_next[i][j].R_y() = layer_v_next[i+1][j].L_y() = avg_vy;
    //     }
    // }
    if(!isGridSymmetric(layer_u_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_next is not symmetric at the beginning computeIIPhase()" << std::endl;
    }
    if(!isGridSymmetric(layer_v_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_v_next is not symmetric at the beginning computeIIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_next))
        std::cout << "layer_u_next cells wrong at the beginning of computeIIPhase()" << std::endl;
    if(!checkCells(layer_v_next))
        std::cout << "layer_v_next cells wrong at the beginning of computeIIPhase()" << std::endl;
    
    /*
        Корректировка потоковых значений
    */
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            // Лямбда для обработки направления
            auto correct_direction = [&](bool is_x_dir) {
                // Получение ссылок на компоненты
                auto& u_cur_face_L  = is_x_dir ? layer_u_current[i_y][i_x].L_x() : layer_u_current[i_y][i_x].L_y();
                auto& u_cur_face_R  = is_x_dir ? layer_u_current[i_y][i_x].R_x() : layer_u_current[i_y][i_x].R_y();
                auto& u_next_face_L = is_x_dir ? layer_u_next[i_y][i_x].L_x()    : layer_u_next[i_y][i_x].L_y();
                auto& u_next_face_R = is_x_dir ? layer_u_next[i_y][i_x].R_x()    : layer_u_next[i_y][i_x].R_y();
                auto& v_cur_face_L  = is_x_dir ? layer_v_current[i_y][i_x].L_x() : layer_v_current[i_y][i_x].L_y();
                auto& v_cur_face_R  = is_x_dir ? layer_v_current[i_y][i_x].R_x() : layer_v_current[i_y][i_x].R_y();
                auto& v_next_face_L = is_x_dir ? layer_v_next[i_y][i_x].L_x()    : layer_v_next[i_y][i_x].L_y();
                auto& v_next_face_R = is_x_dir ? layer_v_next[i_y][i_x].R_x()    : layer_v_next[i_y][i_x].R_y();

                // Вычисление Q_UC и Q_VC
                double Q_UC = (layer_u_half[i_y][i_x].C() - layer_u_current[i_y][i_x].C()) / h_t_2 +
                            (u_cur_face_L + u_cur_face_R) / 2 * (u_cur_face_R - u_cur_face_L) / h_xy;
                
                double Q_VC = (layer_v_half[i_y][i_x].C() - layer_v_current[i_y][i_x].C()) / h_t_2 +
                            (v_cur_face_L + v_cur_face_R) / 2 * (v_cur_face_R - v_cur_face_L) / h_xy;
                
                // Вычисление min/max значений
                auto& u_cur_cell = layer_u_current[i_y][i_x];
                auto& v_cur_cell = layer_v_current[i_y][i_x];
                double u_center  = layer_u_half[i_y][i_x].C();
                double v_center  = layer_v_half[i_y][i_x].C();
                
                double u_max = std::max({u_cur_cell.L_x(), u_cur_cell.R_x(), u_center,
                                        u_cur_cell.L_y(), u_cur_cell.R_y()}) + h_t * Q_UC;
                
                double u_min = std::min({u_cur_cell.L_x(), u_cur_cell.R_x(), u_center,
                                        u_cur_cell.L_y(), u_cur_cell.R_y()}) + h_t * Q_UC;
                
                double v_max = std::max({v_cur_cell.L_x(), v_cur_cell.R_x(), v_center,
                                        v_cur_cell.L_y(), v_cur_cell.R_y()}) + h_t * Q_VC;
                
                double v_min = std::min({v_cur_cell.L_x(), v_cur_cell.R_x(), v_center,
                                        v_cur_cell.L_y(), v_cur_cell.R_y()}) + h_t * Q_VC;
                
                // Лямбда для корректировки значений
                auto clamp_value = [](double& value, double vmin, double vmax) {
                    if (value < vmin) value = vmin;
                    else if (value > vmax) value = vmax;
                };
                
                // Корректировка компонент u
                clamp_value(u_next_face_L, u_min, u_max);
                clamp_value(u_next_face_R, u_min, u_max);
                
                // Корректировка компонент v
                clamp_value(v_next_face_L, v_min, v_max);
                clamp_value(v_next_face_R, v_min, v_max);
            };
            
            // Обработка X и Y направлений
            correct_direction(true);  // X-direction
            correct_direction(false); // Y-direction
        }
    }
    if(!isGridSymmetric(layer_u_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_next is not symmetric after correction in computeIIPhase()" << std::endl;
    }
    if(!isGridSymmetric(layer_v_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_v_next is not symmetric after correction in computeIIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_next))
        std::cout << "layer_u_next cells wrong after correction in computeIIPhase()" << std::endl;
    if(!checkCells(layer_v_next))
        std::cout << "layer_v_next cells wrong after correction in computeIIPhase()" << std::endl;

    /*
        Дивергенизация
    */

    std::vector<Side<double>> RHS(cnt_xy, Side<double>(cnt_xy));        // Правая часть СЛАУ на давление
    
    // Заполнение точек правой части
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            RHS[i_y][i_x].C() = 
            (
                (layer_u_next[i_y][i_x].R_x() - layer_u_next[i_y][i_x].L_x()) / (2 * h_xy) +
                (layer_v_next[i_y][i_x].R_y() - layer_v_next[i_y][i_x].L_y()) / (2 * h_xy)
            );
        }
    }
    
    const double h_inv = 1.0 / (2.0 * h_xy);

    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            size_t left   = (i_x == 0)        ? cnt_xy-1 : i_x-1;
            size_t right  = (i_x == cnt_xy-1) ? 0        : i_x+1;
            size_t bottom = (i_y == 0)        ? cnt_xy-1 : i_y-1;
            size_t top    = (i_y == cnt_xy-1) ? 0        : i_y+1;

            double du_dx = (layer_u_next[i_y][right].C() - layer_u_next[i_y][left].C());
            double dv_dy = (layer_v_next[top][i_x].C() - layer_v_next[bottom][i_x].C());

            RHS[i_y][i_x].C() = h_inv * (du_dx + dv_dy);
        }
    }
    //
    // Поиск консервативного давления методом Гаусса-Зейделя
    //

    // Подготовка коэффициентов для пятидиагональной матрицы
    std::vector<Side<double>> coeff(cnt_xy, Side<double>(cnt_xy));
    const double h2_inv = 1.0 / (h_xy * h_xy);

    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            coeff[i_y][i_x].L_x() = h2_inv;
            coeff[i_y][i_x].R_x() = h2_inv;
            coeff[i_y][i_x].C()   = -4.0 * h2_inv;
            coeff[i_y][i_x].L_y() = h2_inv;
            coeff[i_y][i_x].R_y() = h2_inv;
        }
    }

    // Поиск консервативных значений давления
    conjugateGradient(coeff, layer_p_cons, RHS);
    if(!isGridSymmetric(layer_p_cons, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_p_cons is not symmetric in computeIIPhase()" << std::endl;
    }
    if(!checkCells(layer_p_cons))
        std::cout << "layer_p_cons cells wrong in computeIIPhase()" << std::endl;


    //
    // Поиск окончательных потоковых значений на новом слое
    //

    // Лямбда-функции для вычисления градиентов давления
    auto grad_x_left = [&](size_t i, size_t j) -> double {
        size_t left = (j == 0) ? cnt_xy-1 : j-1;
        return (layer_p_cons[i][j].C() - layer_p_cons[i][left].C()) / h_xy;
    };

    auto grad_x_right = [&](size_t i, size_t j) -> double {
        size_t right = (j == cnt_xy-1) ? 0 : j+1;
        return (layer_p_cons[i][right].C() - layer_p_cons[i][j].C()) / h_xy;
    };

    auto grad_y_bottom = [&](size_t i, size_t j) -> double {
        size_t bottom = (i == 0) ? cnt_xy-1 : i-1;
        return (layer_p_cons[i][j].C() - layer_p_cons[bottom][j].C()) / h_xy;
    };

    auto grad_y_top = [&](size_t i, size_t j) -> double {
        size_t top = (i == cnt_xy-1) ? 0 : i+1;
        return (layer_p_cons[top][j].C() - layer_p_cons[i][j].C()) / h_xy;
    };

    // Коррекция скоростей с учетом градиента давления
    auto correct_velocity = [&](auto& vel_next, size_t i, size_t j) {
        vel_next[i][j].L_x() -= grad_x_left(i, j);
        vel_next[i][j].R_x() -= grad_x_right(i, j);
        vel_next[i][j].L_y() -= grad_y_bottom(i, j);
        vel_next[i][j].R_y() -= grad_y_top(i, j);
    };

    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            correct_velocity(layer_u_next, i_y, i_x);
            correct_velocity(layer_v_next, i_y, i_x);
        }
    }
    if(!isGridSymmetric(layer_u_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_next is not symmetric at the end of computeIIPhase()" << std::endl;
    }
    if(!isGridSymmetric(layer_v_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_v_next is not symmetric at the end of computeIIPhase()" << std::endl;
    }
    if(!checkCells(layer_u_next))
        std::cout << "layer_u_next cells wrong at the end of computeIIPhase()" << std::endl;
    if(!checkCells(layer_v_next))
        std::cout << "layer_v_next cells wrong at the end of computeIIPhase()" << std::endl;
}



void Cabaret::computeIIIPhase () {
    /*
        Вычисление промежуточных значений в центре
    */
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            layer_u_next[i_y][i_x].C() = layer_u_current[i_y][i_x].C() - h_t_2 * (
            (
                layer_u_current[i_y][i_x].R_x() * layer_u_current[i_y][i_x].R_x() -
                layer_u_current[i_y][i_x].L_x() * layer_u_current[i_y][i_x].L_x()
            ) / h_xy +
            (
                layer_u_current[i_y][i_x].R_y() * layer_v_current[i_y][i_x].R_y() -
                layer_u_current[i_y][i_x].L_y() * layer_v_current[i_y][i_x].L_y()
            ) / h_xy);

            layer_v_next[i_y][i_x].C() = layer_v_current[i_y][i_x].C() - h_t_2 * (
            (
                layer_u_current[i_y][i_x].R_x() * layer_v_current[i_y][i_x].R_x() -
                layer_u_current[i_y][i_x].L_x() * layer_v_current[i_y][i_x].L_x()
            ) / h_xy +
            (
                layer_v_current[i_y][i_x].R_y() * layer_v_current[i_y][i_x].R_y() -
                layer_v_current[i_y][i_x].L_y() * layer_v_current[i_y][i_x].L_y()
            ) / h_xy);
        }
    }
    if(!isGridSymmetric(layer_u_next, SymmetryMode::CONSERVATIVE, 1e-7)) {
        std::cout << "layer_u_next is not symmetric in computeIIIPhase() at the beginning" << std::endl;
    }
    if(!checkCells(layer_u_half))
        std::cout << "layer_u_half cells wrong in computeIIIPhase()" << std::endl;
    if(!checkCells(layer_v_half))
        std::cout << "layer_v_half cells wrong in computeIIIPhase()" << std::endl;


    /*
        Поиск давления
    */

    //
    // Поиск правой части
    //

    std::vector<Side<double>> RHS(cnt_xy, Side<double>(cnt_xy));        // Правая часть СЛАУ на давление

    const double factor = -1.0 / (h_t * h_xy);
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            /// Производная по x (компонента u)
            double du;
            if (mode == PERIODIC)
                if (i_x == 0)                       du = layer_u_next[i_y][1].C() - layer_u_next[i_y][cnt_xy-1].C();    // Левая граница
                else if (i_x == cnt_xy-1)           du = layer_u_next[i_y][0].C() - layer_u_next[i_y][cnt_xy-2].C();    // Правая граница
                else                                du = layer_u_next[i_y][i_x+1].C() - layer_u_next[i_y][i_x-1].C();   // Внутренние точки

            else
                if (i_x == 0)                       du = layer_u_next[i_y][1].C();                                      // Левая граница
                else if (i_x == cnt_xy - 1)         du = layer_u_next[i_y][cnt_xy-2].C();                               // Правая граница
                else                                du = layer_u_next[i_y][i_x+1].C() - layer_u_next[i_y][i_x-1].C();   // Внутренние точки

            // Производная по y (компонента v)
            double dv;
            if (mode == PERIODIC) 
                if (i_y == 0)                       dv = layer_v_next[1][i_x].C() - layer_v_next[cnt_xy-1][i_x].C();    // Нижняя граница
                else if (i_y == cnt_xy-1)           dv = layer_v_next[0][i_x].C() - layer_v_next[cnt_xy-2][i_x].C();    // Верхняя граница
                else                                dv = layer_v_next[i_y+1][i_x].C() - layer_v_next[i_y-1][i_x].C();   // Внутренние точки

            else
                if (i_y == 0)                       dv = layer_v_next[1][i_x].C();                                      // Нижняя граница
                else if (i_y == cnt_xy - 1)         dv = layer_v_next[cnt_xy-1][i_x].C();                               // Верхняя граница
                else                                dv = layer_v_next[i_y+1][i_x].C() - layer_v_next[i_y-1][i_x].C();   // Внутренние точки

            RHS[i_y][i_x].C() = factor * (du + dv);
        }
    }
    
    //
    // Поиск консервативного давления методом Гаусса-Зейделя
    //

    // Подготовка коэффициентов для пятидиагональной матрицы
    std::vector<Side<double>> coeff(cnt_xy, Side<double>(cnt_xy));
    const double h2_inv = 1.0 / (h_xy * h_xy);

    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            coeff[i_y][i_x].L_x() = h2_inv;
            coeff[i_y][i_x].R_x() = h2_inv;
            coeff[i_y][i_x].C()   = -4.0 * h2_inv;
            coeff[i_y][i_x].L_y() = h2_inv;
            coeff[i_y][i_x].R_y() = h2_inv;
        }
    }

    // Поиск консервативных значений давления
    conjugateGradient(coeff, layer_p_cons, RHS);
    if(!checkCells(layer_p_cons))
        std::cout << "layer_p_cons cells wrong in computeIIIPhase()" << std::endl;

    //
    // Поиск потоковых значений давления
    //
    auto avg4 = [&](int i1, int j1, int i2, int j2, int i3, int j3, int i4, int j4) {
        double sum = 0.0;
        int count = 0;

        auto add = [&](int i, int j) {
            // Если периодические границы
            if (mode == border_mode::PERIODIC) {
                i = (i + cnt_xy) % cnt_xy;
                j = (j + cnt_xy) % cnt_xy;
                sum += layer_p_cons[i][j].C();
                count++;
            }
            // Если статические
            else {
                if (i >= 0 && i < static_cast<int>(cnt_xy) && j >= 0 && j < static_cast<int>(cnt_xy)) {
                    sum += layer_p_cons[i][j].C();
                    count++;
                }
            }
        };

        add(i1, j1); add(i2, j2); add(i3, j3); add(i4, j4);
        return count ? sum / count : 0.0;
    };

    auto avg2 = [&](int i1, int j1, int i2, int j2) {
        return avg4(i1, j1, i2, j2, -1, -1, -1, -1);
    };

    auto avg1 = [&](int i, int j) {
        return avg4(i, j, -1, -1, -1, -1, -1, -1);
    };

    // Универсальная функция для всех точек сетки
    auto set_pressure = [&](int i, int j) {
        bool left_edge = (j == 0);
        bool right_edge = (j == (int) cnt_xy - 1);
        bool bottom_edge = (i == 0);
        bool top_edge = (i == (int) cnt_xy - 1);

        // индексы соседей
        int im1 = (mode == border_mode::PERIODIC) ? (i - 1 + cnt_xy) % cnt_xy : i - 1;
        int ip1 = (mode == border_mode::PERIODIC) ? (i + 1) % cnt_xy : i + 1;
        int jm1 = (mode == border_mode::PERIODIC) ? (j - 1 + cnt_xy) % cnt_xy : j - 1;
        int jp1 = (mode == border_mode::PERIODIC) ? (j + 1) % cnt_xy : j + 1;

        if (mode == border_mode::PERIODIC) {
            // Периодическая версия
            layer_p_stream[i][j].L_x() = avg4(im1, jm1, i, jm1, im1, j, i, j);
            layer_p_stream[i][j].R_x() = avg4(im1, j, i, j, i, jp1, im1, jp1);
            layer_p_stream[i][j].L_y() = avg4(i, jm1, ip1, jm1, ip1, j, i, j);
            layer_p_stream[i][j].R_y() = avg4(i, j, ip1, j, ip1, jp1, i, jp1);
        } else {
            // Статическая версия
            layer_p_stream[i][j].L_x() = left_edge ?
                (bottom_edge || top_edge ? avg1(i, j) : avg2(i - 1, j, i, j)) :
                avg4(i - 1, j - 1, i, j - 1, i - 1, j, i, j);

            layer_p_stream[i][j].R_x() = right_edge ?
                (bottom_edge || top_edge ? avg1(i, j) : avg2(i - 1, j, i, j)) :
                avg4(i - 1, j, i, j, i - 1, j + 1, i, j + 1);

            layer_p_stream[i][j].L_y() = bottom_edge ?
                (left_edge || right_edge ? avg1(i, j) : avg2(i, j, i + 1, j)) :
                avg4(i, j - 1, i + 1, j - 1, i, j, i + 1, j);

            layer_p_stream[i][j].R_y() = top_edge ?
                (left_edge || right_edge ? avg1(i, j) : avg2(i, j, i, j + 1)) :
                avg4(i, j, i + 1, j, i, j + 1, i + 1, j + 1);
        }
    };

    // Обработка всех точек сетки
    // #pragma omp parallel for collapse(2)
    for (int i = 0; i < static_cast<int>(cnt_xy); i++) {
        for (int j = 0; j < static_cast<int>(cnt_xy); j++) {
            set_pressure(i, j);
        }
    }
    if(!checkCells(layer_u_half))
        std::cout << "layer_p_stream cells wrong in computeIPhase()" << std::endl;
    
    /*
        Вычисление конечных консервативных значений на половинчатом временном слое
    */
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            layer_u_half[i_y][i_x].C() = layer_u_half[i_y][i_x].C() - (h_t_2 / rho) * 
            (
                (layer_p_stream[i_y][i_x].R_x() + layer_p_stream[i_y][i_x].R_y()) -
                (layer_p_stream[i_y][i_x].L_x() + layer_p_stream[i_y][i_x].L_y())
            ) / (h_xy * 2);

            layer_v_half[i_y][i_x].C() = layer_v_half[i_y][i_x].C() - (h_t_2 / rho) * 
            (
                (layer_p_stream[i_y][i_x].R_y() + layer_p_stream[i_y][i_x].L_y()) -
                (layer_p_stream[i_y][i_x].R_x() + layer_p_stream[i_y][i_x].L_x())
            ) / (h_xy * 2);
        }
    }
    // reconcile_faces(layer_u_next, true, true);
    // reconcile_faces(layer_v_next, true, true);
    if(!checkCells(layer_u_half))
        std::cout << "layer_u_half cells wrong in end of computeIIIPhase()" << std::endl;
    if(!checkCells(layer_v_half))
        std::cout << "layer_v_half cells wrong in end of computeIIIPhase()" << std::endl;
}



double Cabaret::getH_xy() {
    return h_xy;
}

double Cabaret::getH_t() {
    return h_t;
}

std::vector<Side<double>>& Cabaret::getU() {
    return layer_u_current;
}

std::vector<Side<double>>& Cabaret::getP() {
    return layer_p_cons;
}

std::vector<Side<double>>& Cabaret::getV() {
    return layer_v_current;
}

void Cabaret::computeTau() {
    // Составление векторов центральных точек
    std::vector<double> vec_u;
    std::vector<double> vec_v;

    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            double u_abs = std::abs(layer_u_current[i_y][i_x].C());
            double v_abs = std::abs(layer_v_current[i_y][i_x].C());
            if (u_abs < 1e-12) u_abs = 1e-12;
            if (v_abs < 1e-12) v_abs = 1e-12;
            vec_u.push_back(h_xy / u_abs);
            vec_v.push_back(h_xy / v_abs);
        }
    }

    auto min_u = std::min_element(vec_u.begin(), vec_u.end());
    auto min_v = std::min_element(vec_v.begin(), vec_v.end());

    auto min_u_1 = std::max(1e-2, *min_u);
    auto min_v_1 = std::max(1e-2, *min_v);
    
    h_t = CFL * std::min(min_u_1, min_v_1);
    h_t_2 = h_t / 2;
    cur_t += h_t;

    grid_t.push_back(cur_t);
}

std::vector<double>& Cabaret::getGridT() {
    return grid_t;
}

void Cabaret::goToNextStep() {
    layer_u_current.swap(layer_u_next);
    layer_v_current.swap(layer_v_next);

    zeroize(layer_u_half);
    zeroize(layer_u_next);

    zeroize(layer_v_half);
    zeroize(layer_v_next);
}

void Cabaret::zeroize(std::vector<Side<double>>& data) {
    // #pragma omp parallel for collapse(2)
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            auto& cell = data[i_y][i_x];
            cell.L_x() = 0.0;
            cell.R_x() = 0.0;
            cell.L_y() = 0.0;
            cell.R_y() = 0.0;
            cell.C() = 0.0;
        }
    }
}



// Вспомогательные функции для метода сопряженных градиентов
void Cabaret::matrixVectorProduct(std::vector<Side<double>>& coeff, std::vector<Side<double>>& x, std::vector<Side<double>>& result) {
    // Обнуляем результат
    zeroize(result);
    
    for (size_t i_y = 0; i_y < cnt_xy; i_y++) {
        for (size_t i_x = 0; i_x < cnt_xy; i_x++) {
            // Определение индексов соседей с учётом периодичности
            size_t left_x   = (i_x == 0)        ? cnt_xy - 1 : i_x - 1;
            size_t right_x  = (i_x == cnt_xy-1) ? 0          : i_x + 1;
            size_t bottom_y = (i_y == 0)        ? cnt_xy - 1 : i_y - 1;
            size_t top_y    = (i_y == cnt_xy-1) ? 0          : i_y + 1;
            
            // Вычисление произведения матрицы на вектор для ячейки (i_y, i_x)
            result[i_y][i_x].C() = 
                coeff[i_y][i_x].C()   * x[i_y][i_x].C() +
                coeff[i_y][i_x].L_x() * x[i_y][left_x].C() +
                coeff[i_y][i_x].R_x() * x[i_y][right_x].C() +
                coeff[i_y][i_x].L_y() * x[bottom_y][i_x].C() +
                coeff[i_y][i_x].R_y() * x[top_y][i_x].C();
        }
    }
}



double Cabaret::dotProduct(const std::vector<Side<double>>& a, const std::vector<Side<double>>& b) {
    double result = 0.0;
    for (size_t i = 0; i < cnt_xy; i++) {
        for (size_t j = 0; j < cnt_xy; j++) {
            result += a[i][j].C() * b[i][j].C();
        }
    }
    return result;
}



double Cabaret::norm(const std::vector<Side<double>>& a) {
    return std::sqrt(dotProduct(a, a));
}

template<typename Layer>
void Cabaret::reconcile_faces(Layer& layer, bool periodic_x /*= false*/, bool periodic_y /*= false*/)
{
    // --- vertical faces (x direction) ---
    // для каждой строки i: копируем R_x(i,j) -> L_x(i, j+1)
    for (size_t i = 0; i < cnt_xy; ++i)
        for (size_t j = 0; j < cnt_xy; ++j)
        {
            size_t j_to = j + 1;
            if (j_to >= cnt_xy)
            {
                if (!periodic_x) break;         // за пределами сетки, и периодичность отключена -> ничего не делаем
                j_to = 0;                       // периодическая обёртка
            }
            auto val = layer[i][j].R_x();
            layer[i][j_to].L_x() = val;
        }

    // --- horizontal faces (y direction) ---
    // для каждого столбца j: копируем R_y(i,j) -> L_y(i+1, j)
    for (size_t i = 0; i < cnt_xy; ++i)
    {
        size_t i_to = i + 1;
        if (i_to >= cnt_xy)
        {
            if (!periodic_y) break;             // за пределами, и периодичности нет -> останавливаемся
            i_to = 0;                            // периодическая обёртка
        }

        for (size_t j = 0; j < cnt_xy; ++j)
        {
            auto val = layer[i][j].R_y();
            layer[i_to][j].L_y() = val;
        }
    }
}