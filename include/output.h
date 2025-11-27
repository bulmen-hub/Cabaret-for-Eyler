#ifndef OUTPUT_H
#define OUTPUT_H

#include "cabaret.h"
#include <fstream>
#include <string>

// Бинарный Tecplot (TecIO)
void tecplotInitFile(const std::string& filename);

// Запись одного временного слоя в Tecplot (берёт всё из Cabaret)
void tecplotWriteZone(double t_cur, const Cabaret& solver);

void tecplotCloseFile();

// Текстовая версия (ASCII Tecplot / просто табличка)
void writeTimeLayerToTecplot(
    std::ofstream& file_output,
    double t_cur,
    const Cabaret& solver
);

#endif // OUTPUT_H