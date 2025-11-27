#include "../include/output.h"
#include "../lib/tecio/include/TECIO.h"
#include <vector>
#include <iostream>
#include <sstream>
#include <iomanip>

void tecplotInitFile(const std::string& filename)
{
    INTEGER4 Debug    = 0;
    INTEGER4 FileType = 0; // 0 = FULL
    INTEGER4 VIsDouble = 1;

    std::string title     = "Cabaret Solution";
    std::string variables = "X Y U V P "
                            "U_Lx U_Rx U_Ly U_Ry "
                            "V_Lx V_Rx V_Ly V_Ry "
                            "Divergence";
    std::string scratch   = ".";

    INTEGER4 result = TECINI112(
        const_cast<char*>(title.c_str()),
        const_cast<char*>(variables.c_str()),
        const_cast<char*>(filename.c_str()),
        const_cast<char*>(scratch.c_str()),
        &FileType,
        &Debug,
        &VIsDouble
    );

    if (result != 0) {
        std::cerr << "Error initializing Tecplot file, TECINI112 returned "
                  << result << std::endl;
    }
}

void tecplotWriteZone(double t_cur, const Cabaret& solver)
{
    const std::size_t nx = solver.nx();
    const std::size_t ny = solver.ny();
    const double x_min   = solver.x_min();
    const double y_min   = solver.y_min();
    const double hx      = solver.hx();
    const double hy      = solver.hy();

    const auto& u_cc = solver.u_center().data();     // ny × nx
    const auto& v_cc = solver.v_center().data();
    const auto& p_cc = solver.p_center().data();

    const auto& u_fx = solver.u_face_x().data();     // ny × (nx+1)
    const auto& v_fx = solver.v_face_x().data();
    const auto& u_fy = solver.u_face_y().data();     // (ny+1) × nx
    const auto& v_fy = solver.v_face_y().data();

    const std::size_t numPts = nx * ny;

    std::vector<double> X(numPts);
    std::vector<double> Y(numPts);
    std::vector<double> U(numPts);
    std::vector<double> V(numPts);
    std::vector<double> P(numPts);

    std::vector<double> U_Lx(numPts);
    std::vector<double> U_Rx(numPts);
    std::vector<double> U_Ly(numPts);
    std::vector<double> U_Ry(numPts);

    std::vector<double> V_Lx(numPts);
    std::vector<double> V_Rx(numPts);
    std::vector<double> V_Ly(numPts);
    std::vector<double> V_Ry(numPts);

    std::vector<double> Divergence(numPts);

    // Заполняем массивы по ячейкам (центр + грани вокруг)
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            const std::size_t k = j * nx + i;

            double xc = x_min + (static_cast<double>(i) + 0.5) * hx;
            double yc = y_min + (static_cast<double>(j) + 0.5) * hy;

            X[k] = xc;
            Y[k] = yc;

            double uC = u_cc(j, i);
            double vC = v_cc(j, i);
            double pC = p_cc(j, i);

            U[k] = uC;
            V[k] = vC;
            P[k] = pC;

            // Грани вокруг ячейки (j,i)
            double u_lx = u_fx(j, i);     // левая вертикальная грань
            double u_rx = u_fx(j, i+1);   // правая вертикальная грань
            double u_ly = u_fy(j,   i);   // нижняя горизонтальная грань
            double u_ry = u_fy(j+1, i);   // верхняя горизонтальная грань

            double v_lx = v_fx(j, i);
            double v_rx = v_fx(j, i+1);
            double v_ly = v_fy(j,   i);
            double v_ry = v_fy(j+1, i);

            U_Lx[k] = u_lx;
            U_Rx[k] = u_rx;
            U_Ly[k] = u_ly;
            U_Ry[k] = u_ry;

            V_Lx[k] = v_lx;
            V_Rx[k] = v_rx;
            V_Ly[k] = v_ly;
            V_Ry[k] = v_ry;

            // Дивергенция по классической формуле через потоки
            double dx = hx;
            double dy = hy;

            double div = 0.0;
            if (dx != 0.0 && dy != 0.0) {
                div = (u_rx - u_lx) / dx + (v_ry - v_ly) / dy;
            }
            Divergence[k] = div;
        }
    }

        // --- Tecplot: создаём зону и пишем данные ---

    INTEGER4 zoneType = 0; // 0 = Ordered
    INTEGER4 numPtsTec = static_cast<INTEGER4>(numPts);
    INTEGER4 numElems  = 0;     // для point-зоны (узловая, без элементов)

    INTEGER4 IMax = static_cast<INTEGER4>(nx);
    INTEGER4 JMax = static_cast<INTEGER4>(ny);
    INTEGER4 KMax = 1;

    // Для nodal ordered зоны ячейковые размеры можно оставить нулём
    INTEGER4 ICellMax = 0;
    INTEGER4 JCellMax = 0;
    INTEGER4 KCellMax = 0;

    double   solutionTime = t_cur;
    INTEGER4 strandID     = 0;
    INTEGER4 parentZone   = 0;
    INTEGER4 isBlock      = 1;      // бинарный блоковый формат
    INTEGER4 nFConns      = 0;
    INTEGER4 fNMode       = 0;
    INTEGER4 totalNumFaceNodes        = 0;
    INTEGER4 totalNumBndryFaces       = 0;
    INTEGER4 totalNumBndryConnections = 0;
    INTEGER4 shareConnFromZone        = 0;

    // пассивные/локейшены/шаринг переменных — по нулям
    INTEGER4* passiveVarList      = nullptr;
    INTEGER4* valueLocation       = nullptr;
    INTEGER4* shareVarFromZone    = nullptr;

    std::ostringstream zname;
    zname << "T = " << std::setprecision(6) << t_cur;

    INTEGER4 result = TECZNE112(
        const_cast<char*>(zname.str().c_str()),
        &zoneType,
        &numPtsTec,               // IMxOrNumPts
        &numElems,                // JMxOrNumElements (для point-зоны можем оставить 0)
        &KMax,                    // KMxOrNumFaces (1)
        &ICellMax,
        &JCellMax,
        &KCellMax,
        &solutionTime,
        &strandID,
        &parentZone,
        &isBlock,
        &nFConns,
        &fNMode,
        &totalNumFaceNodes,
        &totalNumBndryFaces,
        &totalNumBndryConnections,
        passiveVarList,
        valueLocation,
        shareVarFromZone,
        &shareConnFromZone
    );

    if (result != 0) {
        std::cerr << "Error creating Tecplot zone, TECZNE112 returned "
                  << result << std::endl;
        return;
    }

    // Запись данных переменных (все double)
    INTEGER4 isDouble = 1;

    std::vector<double*> varPtrs = {
        X.data(), Y.data(),
        U.data(), V.data(), P.data(),
        U_Lx.data(), U_Rx.data(), U_Ly.data(), U_Ry.data(),
        V_Lx.data(), V_Rx.data(), V_Ly.data(), V_Ry.data(),
        Divergence.data()
    };

    for (std::size_t i = 0; i < varPtrs.size(); ++i) {
        result = TECDAT112(&numPtsTec, varPtrs[i], &isDouble);
        if (result != 0) {
            std::cerr << "Error writing Tecplot data for var " << i
                      << ", TECDAT112 returned " << result << std::endl;
            return;
        }
    }
}

void tecplotCloseFile()
{
    INTEGER4 result = TECEND112();
    if (result != 0) {
        std::cerr << "Error closing Tecplot file, TECEND112 returned "
                  << result << std::endl;
    }
}

// ====================== ТЕКСТОВАЯ ВЕРСИЯ ======================

void writeTimeLayerToTecplot(
    std::ofstream& file_output,
    double t_cur,
    const Cabaret& solver
)
{
    const std::size_t nx = solver.nx();
    const std::size_t ny = solver.ny();
    const double x_min   = solver.x_min();
    const double y_min   = solver.y_min();
    const double hx      = solver.hx();
    const double hy      = solver.hy();

    const auto& u_cc = solver.u_center().data();
    const auto& v_cc = solver.v_center().data();
    const auto& p_cc = solver.p_center().data();

    const auto& u_fx = solver.u_face_x().data();
    const auto& v_fx = solver.v_face_x().data();
    const auto& u_fy = solver.u_face_y().data();
    const auto& v_fy = solver.v_face_y().data();

    file_output << "# t = " << std::scientific << std::setprecision(15)
                << t_cur << "\n";
    file_output << "# X Y U V P "
                   "U_Lx U_Rx U_Ly U_Ry "
                   "V_Lx V_Rx V_Ly V_Ry "
                   "Divergence\n";

    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            double xc = x_min + (static_cast<double>(i) + 0.5) * hx;
            double yc = y_min + (static_cast<double>(j) + 0.5) * hy;

            double uC = u_cc(j, i);
            double vC = v_cc(j, i);
            double pC = p_cc(j, i);

            double u_lx = u_fx(j, i);
            double u_rx = u_fx(j, i+1);
            double u_ly = u_fy(j,   i);
            double u_ry = u_fy(j+1, i);

            double v_lx = v_fx(j, i);
            double v_rx = v_fx(j, i+1);
            double v_ly = v_fy(j,   i);
            double v_ry = v_fy(j+1, i);

            double dx = hx;
            double dy = hy;

            double div = 0.0;
            if (dx != 0.0 && dy != 0.0) {
                div = (u_rx - u_lx) / dx + (v_ry - v_ly) / dy;
            }

            file_output << std::scientific << std::setprecision(15)
                        << xc << ' ' << yc << ' '
                        << uC << ' ' << vC << ' ' << pC << ' '
                        << u_lx << ' ' << u_rx << ' ' << u_ly << ' ' << u_ry << ' '
                        << v_lx << ' ' << v_rx << ' ' << v_ly << ' ' << v_ry << ' '
                        << div << '\n';
        }
    }
    file_output.flush();
}