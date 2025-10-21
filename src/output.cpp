#include "../include/output.h"
#include "../lib/tecio/include/TECIO.h"
#include <iostream>
#include <sstream>
#include <iomanip>

void tecplotInitFile(const std::string& filename) {
    INTEGER4 debug = 0;
    INTEGER4 fileType = 0; // 0 = FULL
    INTEGER4 fileFormat = 0; // 0 = PLT
    
    std::string title = "Cabaret Solution";
    std::string variables = "X Y U V P U_Lx U_Rx U_Ly U_Ry V_Lx V_Rx V_Ly V_Ry Divergence";
    
    INTEGER4 result = TECINI112(
        const_cast<char*>(title.c_str()),
        const_cast<char*>(variables.c_str()),
        const_cast<char*>(filename.c_str()),
        const_cast<char*>("."),
        &fileType,
        &debug,
        &fileFormat
    );
    
    if (result != 0) {
        std::cerr << "Error initializing Tecplot file" << std::endl;
        return;
    }
    
    std::cout << "Tecplot file initialized: " << filename << std::endl;
}

void tecplotWriteZone(
    double t_cur,
    const std::vector<Side<double>>& layer_u,
    const std::vector<Side<double>>& layer_v,
    const std::vector<Side<double>>& layer_p,
    const std::vector<Side<std::pair<double, double>>>& grid_xy) {
    
    size_t cnt_xy = layer_u.size();
    
    // Подготовка данных для tecio
    std::vector<double> x, y, u, v, p;
    std::vector<double> u_lx, u_rx, u_ly, u_ry;
    std::vector<double> v_lx, v_rx, v_ly, v_ry;
    std::vector<double> divergence;
    
    // Заполнение массивов данными
    for (size_t i_y = 0; i_y < cnt_xy; ++i_y) {
        for (size_t i_x = 0; i_x < cnt_xy; ++i_x) {
            auto& cell_xy = grid_xy[i_y][i_x];
            
            x.push_back(cell_xy.C().first);
            y.push_back(cell_xy.C().second);
            u.push_back(layer_u[i_y][i_x].C());
            v.push_back(layer_v[i_y][i_x].C());
            p.push_back(layer_p[i_y][i_x].C());
            
            u_lx.push_back(layer_u[i_y][i_x].L_x());
            u_rx.push_back(layer_u[i_y][i_x].R_x());
            u_ly.push_back(layer_u[i_y][i_x].L_y());
            u_ry.push_back(layer_u[i_y][i_x].R_y());
            
            v_lx.push_back(layer_v[i_y][i_x].L_x());
            v_rx.push_back(layer_v[i_y][i_x].R_x());
            v_ly.push_back(layer_v[i_y][i_x].L_y());
            v_ry.push_back(layer_v[i_y][i_x].R_y());
            
            // Вычисление дивергенции
            double dx = cell_xy.R_x().first - cell_xy.L_x().first;
            double dy = cell_xy.R_y().second - cell_xy.L_y().second;
            double div = 0.0;
            if (std::abs(dx) > 1e-10 && std::abs(dy) > 1e-10) {
                div = (layer_u[i_y][i_x].R_x() - layer_u[i_y][i_x].L_x()) / dx + 
                      (layer_v[i_y][i_x].R_y() - layer_v[i_y][i_x].L_y()) / dy;
            }
            divergence.push_back(div);
        }
    }
    
    // Параметры зоны
    std::stringstream zone_name;
    zone_name << "t=" << std::scientific << std::setprecision(6) << t_cur;
    
    INTEGER4 zoneType = 0; // Ordered
    INTEGER4 imax = cnt_xy;
    INTEGER4 jmax = cnt_xy;
    INTEGER4 kmax = 1;
    INTEGER4 numPts = imax * jmax * kmax;
    INTEGER4 icellmax = 0;
    INTEGER4 jcellmax = 0;
    INTEGER4 kcellmax = 0;
    INTEGER4 strandID = 1;
    INTEGER4 parentZone = 0;
    INTEGER4 isBlock = 1; // Block format
    INTEGER4 nFConns = 0;
    INTEGER4 fNMode = 0;
    INTEGER4 totalNumFaceNodes = 1;
    INTEGER4 totalNumBndryFaces = 1;
    INTEGER4 totalNumBndryConnections = 1;
    INTEGER4 sharConnFromZone = 0;
    
    // Создание зоны
    INTEGER4 result = TECZNE112(
        const_cast<char*>(zone_name.str().c_str()),
        &zoneType,
        &imax,
        &jmax,
        &kmax,
        &icellmax,
        &jcellmax,
        &kcellmax,
        &t_cur,
        &strandID,
        &parentZone,
        &isBlock,
        &nFConns,
        &fNMode,
        &totalNumFaceNodes,
        &totalNumBndryFaces,
        &totalNumBndryConnections,
        NULL,
        NULL,
        NULL,
        &sharConnFromZone
    );
    
    if (result != 0) {
        std::cerr << "Error creating zone" << std::endl;
        return;
    }
    
    // Запись данных
    INTEGER4 isDouble = 1; // Используем double
    
    // Массив указателей на данные
    std::vector<double*> varPtrs = {x.data(), y.data(), u.data(), v.data(), p.data(),
                                   u_lx.data(), u_rx.data(), u_ly.data(), u_ry.data(),
                                   v_lx.data(), v_rx.data(), v_ly.data(), v_ry.data(),
                                   divergence.data()};
    
    // Запись всех переменных
    for (size_t i = 0; i < varPtrs.size(); ++i) {
        result = TECDAT112(&numPts, varPtrs[i], &isDouble);
        if (result != 0) {
            std::cerr << "Error writing variable " << i << std::endl;
            return;
        }
    }
}

void tecplotCloseFile() {
    TECEND112();
    std::cout << "Tecplot file closed" << std::endl;
}



void writeTimeLayerToTecplot(
    std::ofstream& file_output,
    double t_cur,
    std::vector<Side<double>>& layer_u,
    std::vector<Side<double>>& layer_v,
    std::vector<Side<double>>& layer_p,
    std::vector<Side<std::pair<double, double>>>& grid_xy
) {
    size_t cnt_xy = layer_u.size();

    file_output << "ZONE T=\"t=" << t_cur << "\", STRANDID=1, SOLUTIONTIME=" << t_cur 
                << ", I=" << cnt_xy << ", J=" << cnt_xy << ", F=POINT" << std::endl;

    for (size_t i_y = 0; i_y < cnt_xy; ++i_y) {
        for (size_t i_x = 0; i_x < cnt_xy; ++i_x) {
            auto& cell_xy = grid_xy[i_y][i_x];
            double x = cell_xy.C().first;
            double y = cell_xy.C().second;

            double u = layer_u[i_y][i_x].C();
            double v = layer_v[i_y][i_x].C();
            double p = layer_p[i_y][i_x].C();

            double u_lx = layer_u[i_y][i_x].L_x();
            double u_rx = layer_u[i_y][i_x].R_x();
            double u_ly = layer_u[i_y][i_x].L_y();
            double u_ry = layer_u[i_y][i_x].R_y();

            double v_lx = layer_v[i_y][i_x].L_x();
            double v_rx = layer_v[i_y][i_x].R_x();
            double v_ly = layer_v[i_y][i_x].L_y();
            double v_ry = layer_v[i_y][i_x].R_y();

            double dx = cell_xy.R_x().first - cell_xy.L_x().first;
            double dy = cell_xy.R_y().second - cell_xy.L_y().second;
            double diverg = (dx != 0.0 && dy != 0.0) ? 
                (u_rx - u_lx) / dx + (v_ry - v_ly) / dy : 0.0;

            file_output << std::scientific << std::setprecision(15)
                        << x << ' ' << y << ' ' << u << ' ' << v << ' ' << p << ' ' 
                        << u_lx << ' ' << u_rx << ' ' << u_ly << ' ' << u_ry << ' ' 
                        << v_lx << ' ' << v_rx << ' ' << v_ly << ' ' << v_ry << ' ' 
                        << diverg << std::endl;
        }
    }
    file_output.flush();
}