#ifndef MAIN_H
#define MAIN_H

#include "cabaret.h"
#include "functions.h"
#include "output.h"
// #include "debug.h"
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


#endif