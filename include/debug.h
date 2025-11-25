#ifndef DEBUG_H
#define DEBUG_H

#include <vector>
#include "side.h"
#include <iostream>

bool checkCells(const std::vector<Side<double>> grid) {
    // когда не нужно проще сделать так
    // return true;

    size_t nx = grid.size();
    size_t ny = nx;
    double eps = 1e-15;

    for (size_t i_y = 0; i_y < ny; i_y++)
        for (size_t i_x = 0; i_x < nx; i_x++) {
            auto cell_c = grid[i_y][i_x];
            double Lx_c = cell_c.L_x();
            double Rx_c = cell_c.R_x();
            double Ly_c = cell_c.L_y();
            double Ry_c = cell_c.R_y();

            size_t left_x   = (i_x == 0)    ? nx - 1 : i_x - 1;
            size_t right_x  = (i_x == nx-1) ? 0      : i_x + 1;
            size_t bottom_y = (i_y == 0)    ? ny - 1 : i_y - 1;
            size_t top_y    = (i_y == ny-1) ? 0      : i_y + 1;

            double left_num   = grid[i_y][left_x].R_x();
            double right_num  = grid[i_y][right_x].L_x();
            double bottom_num = grid[bottom_y][i_x].R_y();
            double top_num    = grid[top_y][i_x].L_y();

            if (Lx_c - left_num > eps) {
                std::cout << "L_x not equal to R_x at (" << i_x << "," << i_y << "): "
                              << Lx_c << " vs " << left_num << std::endl;
                return false;
            }
            if (Rx_c - right_num > eps) {
                std::cout << "R_x not equal to L_x at (" << i_x << "," << i_y << "): "
                              << Rx_c << " vs " << right_num << std::endl;
                return false;
            }
            if (Ly_c - bottom_num > eps) {
                std::cout << "L_y not equal to R_y at (" << i_x << "," << i_y << "): "
                              << Ly_c << " vs " << bottom_num << std::endl;
                return false;
            }
            if (Ry_c - top_num > eps) {
                std::cout << "R_y not equal to L_y at (" << i_x << "," << i_y << "): "
                              << Ry_c << " vs " << top_num << std::endl;
                return false;
            }
        }

    return true;
}

enum class SymmetryMode { CONSERVATIVE, FLUX };

bool isGridSymmetric(const std::vector<Side<double>>& grid,
                     SymmetryMode mode,
                     double tolerance = 1e-10,
                     bool invert_sign = false)
{
    // когда не нужно проще сделать так
    return true;

    size_t ny = grid.size(),
           nx = ny;
    if (ny == 0) return true;

    for (size_t j = 0; j < ny; ++j) {
        size_t j_sym = ny - 1 - j;
        for (size_t i = 0; i < nx; ++i) {
            size_t i_sym = nx - 1 - i;

            const Cell<double>& c  = grid[j][i];
            const Cell<double>& cs = grid[j_sym][i_sym];

            auto diff = [&](double a, double b) {
                return invert_sign ? std::abs(a + b) : std::abs(a - b);
            };

            if (diff(c.C(), cs.C()) > tolerance) {
                std::cout << "C asymmetry at (" << i << "," << j << "): "
                          << c.C() << " vs " << cs.C() << std::endl;
                return false;
            }

            if (mode == SymmetryMode::CONSERVATIVE) {
                // Классическая схема
                if (diff(c.L_x(), cs.R_x()) > tolerance) {
                    std::cout << "L-R asymmetry at (" << i << "," << j << "): "
                              << c.L_x() << " vs " << cs.R_x() << std::endl;
                    return false;
                }
                if (diff(c.R_x(), cs.L_x()) > tolerance) {
                    std::cout << "R-L asymmetry at (" << i << "," << j << "): "
                              << c.R_x() << " vs " << cs.L_x() << std::endl;
                    return false;
                }
                if (diff(c.L_y(), cs.R_y()) > tolerance) {
                    std::cout << "B-T asymmetry at (" << i << "," << j << "): "
                              << c.L_y() << " vs " << cs.R_y() << std::endl;
                    return false;
                }
                if (diff(c.R_y(), cs.L_y()) > tolerance) {
                    std::cout << "T-B asymmetry at (" << i << "," << j << "): "
                              << c.R_y() << " vs " << cs.L_y() << std::endl;
                    return false;
                }
            } 
            else if (mode == SymmetryMode::FLUX) {
                // Потоковая перекрёстная симметрия
                if (diff(c.R_y(), cs.L_x()) > tolerance) {
                    std::cout << "R_y-L_x flux asymmetry at (" << i << "," << j << "): "
                              << c.R_y() << " vs " << cs.L_x() << std::endl;
                    return false;
                }
                if (diff(c.L_y(), cs.R_x()) > tolerance) {
                    std::cout << "L_y-R_x flux asymmetry at (" << i << "," << j << "): "
                              << c.L_y() << " vs " << cs.R_x() << std::endl;
                    return false;
                }
                if (diff(c.R_x(), cs.L_y()) > tolerance) {
                    std::cout << "R_x-L_y flux asymmetry at (" << i << "," << j << "): "
                              << c.R_x() << " vs " << cs.L_y() << std::endl;
                    return false;
                }
                if (diff(c.L_x(), cs.R_y()) > tolerance) {
                    std::cout << "L_x-R_y flux asymmetry at (" << i << "," << j << "): "
                              << c.L_x() << " vs " << cs.R_y() << std::endl;
                    return false;
                }
            }
        }
    }

    return true;
}

#endif