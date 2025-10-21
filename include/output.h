#ifndef OUTPUT_H
#define OUTPUT_H

#include "cabaret.h"
#include <fstream>
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>
#include <iostream>

// Бинарная версия
void tecplotInitFile(
    const std::string& filename);

void tecplotWriteZone(
    double t_cur,
    const std::vector<Side<double>>& layer_u,
    const std::vector<Side<double>>& layer_v,
    const std::vector<Side<double>>& layer_p,
    const std::vector<Side<std::pair<double, double>>>& grid_xy);

void tecplotCloseFile();

// Текстовая версия
void writeTimeLayerToTecplot(
    std::ofstream& file_output,
    double t_cur,
    std::vector<Side<double>>& layer_u,
    std::vector<Side<double>>& layer_v,
    std::vector<Side<double>>& layer_p,
    std::vector<Side<std::pair<double, double>>>& grid_xy
);

#endif