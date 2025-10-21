#ifndef MAIN_H
#define MAIN_H

#include "cabaret.h"
#include "functions.h"
#include "output.h"
#include <fstream>
#include <iostream>

std::vector<Side<std::pair<double, double>>> setGrid(int L, size_t cnt_xy) {
    std::vector<Side<std::pair<double, double>>> grid;
    size_t num_cells = cnt_xy;
    grid.reserve(num_cells);

    double h = static_cast<double>(L) / num_cells;              // Шаг сетки

    for (size_t j = 0; j < num_cells; ++j) {                    // Перебор ячеек по Y
        Side<std::pair<double, double>> side(num_cells);        // Создание слоя с ячейками по X
        
        for (size_t i = 0; i < num_cells; ++i) {                // Перебор ячеек по X
            // Координаты границ ячейки
            double x_left = i * h;
            double x_right = (i + 1) * h;
            double y_bottom = j * h;
            double y_top = (j + 1) * h;

            // Точки ячейки согласно схеме:
            // L (i, j+0.5), R (i+1, j+0.5)
            // B (i+0.5, j), T (i+0.5, j+1)
            // Центр (i+0.5, j+0.5)
            Cell<std::pair<double, double>> cell(
                {x_left, (j + 0.5) * h},            // L
                {(i + 0.5) * h, y_bottom},          // B
                {x_right, (j + 0.5) * h},           // R
                {(i + 0.5) * h, y_top},             // T
                {(i + 0.5) * h, (j + 0.5) * h}      // Центр
            );
            
            side[i] = cell;     // Добавляем ячейку в слой
        }
        grid.push_back(side);   // Добавляем слой в сетку
    }
    return grid;
}


bool isGridSymmetric(const std::vector<Side<double>>& grid, double tolerance = 1e-10) {
    size_t ny = grid.size();
    if (ny == 0) return true;
    
    size_t nx = ny;
    
    for (size_t j = 0; j < ny; ++j) {
        size_t j_sym = ny - 1 - j;  // Симметричный индекс по y
        
        for (size_t i = 0; i < nx; ++i) {
            size_t i_sym = nx - 1 - i;  // Симметричный индекс по x
            
            const Cell<double>& cell = grid[j][i];
            const Cell<double>& cell_sym = grid[j_sym][i_sym];
            
            // Проверяем симметричность значений в ячейках
            // Для консервативных слоев конфигурация:
            //     T
            //   L C R
            //     B
            
            // Центральное значение должно быть одинаковым
            if (std::abs(cell.C() - cell_sym.C()) > tolerance) {
                std::cout << "Center asymmetry at (" << i << "," << j << "): " 
                          << cell.C() << " vs " << cell_sym.C() << std::endl;
                return false;
            }
            
            // Левое значение должно быть равно правому в симметричной ячейке
            if (std::abs(cell.L_x() - cell_sym.R_x()) > tolerance) {
                std::cout << "L-R asymmetry at (" << i << "," << j << "): " 
                          << cell.L_x() << " vs " << cell_sym.R_x() << std::endl;
                return false;
            }
            
            // Правое значение должно быть равно левому в симметричной ячейке
            if (std::abs(cell.R_x() - cell_sym.L_x()) > tolerance) {
                std::cout << "R-L asymmetry at (" << i << "," << j << "): " 
                          << cell.R_x() << " vs " << cell_sym.L_x() << std::endl;
                return false;
            }
            
            // Нижнее значение должно быть равно верхнему в симметричной ячейке
            if (std::abs(cell.L_y() - cell_sym.R_y()) > tolerance) {
                std::cout << "B-T asymmetry at (" << i << "," << j << "): " 
                          << cell.L_y() << " vs " << cell_sym.R_y() << std::endl;
                return false;
            }
            
            // Верхнее значение должно быть равно нижнему в симметричной ячейке
            if (std::abs(cell.R_y() - cell_sym.L_y()) > tolerance) {
                std::cout << "T-B asymmetry at (" << i << "," << j << "): " 
                          << cell.R_y() << " vs " << cell_sym.L_y() << std::endl;
                return false;
            }
        }
    }
    
    return true;
}


#endif