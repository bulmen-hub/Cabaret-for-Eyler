#include "../include/main.h"
#include <chrono> 
#include <iomanip>

int main() {
    auto start_time = std::chrono::high_resolution_clock::now();

    std::vector<Side<std::pair<double, double>>> grid_xy = setGrid(L, cnt_xy);
    std::cout << "Grid set" << std::endl;

    Cabaret cabaret(L, cnt_xy, grid_xy, start_u, start_v, rho_0, PERIODIC);
    std::cout << "Cabaret initialized " << std::endl; 

    // Версия для ASCII
    // std::ofstream file_output("data.dat");

    // file_output << "VARIABLES = \"x\", \"y\", \"u\", \"v\", \"p\", \"u_lx\", \"u_rx\", \"u_ly\", \"u_ry\", \"v_lx\", \"v_rx\", \"v_ly\", \"v_ry\", \"diverg\"" << std::endl;
    // writeTimeLayerToTecplot(file_output, 0.0, 
    //                        cabaret.getU(), 
    //                        cabaret.getV(), 
    //                        cabaret.getP(), 
    //                        grid_xy);

    // Версия для бинарных данных
    std::string file = "data.plt";
    
    tecplotInitFile(file);
    
    tecplotWriteZone(0.0,
                    cabaret.getU(), 
                    cabaret.getV(), 
                    cabaret.getP(), 
                    grid_xy);

    double t = 0;
    int a = 0;
        
    while (t <= T) {
        cabaret.computeTau();
        double h_t = cabaret.getH_t();
        t += h_t;
        // if (a % 10 == 0)
            std::cout << "Current t = " << t << std::endl;

        cabaret.computeIPhase();
        // if (a % 10 == 0)
            std::cout << "Phase I completed" << std::endl;
        // if (!isGridSymmetric(cabaret.getP(), SymmetryMode::CONSERVATIVE, 1e-4))
        // if (!checkCells(cabaret.getP()))
            // break;

        cabaret.computeIIPhase();
        // if (a % 10 == 0)
            std::cout << "Phase II completed" << std::endl;
        // if (!isGridSymmetric(cabaret.getP(), SymmetryMode::CONSERVATIVE, 1e-4))
        // if (!checkCells(cabaret.getP()))
            // break;

        cabaret.computeIIIPhase();
        // if (a % 10 == 0)
            std::cout << "Phase III completed" << std::endl << std::endl;
        // if (!isGridSymmetric(cabaret.getP(), SymmetryMode::CONSERVATIVE, 1e-4))
        // if (!checkCells(cabaret.getP()))
            // break;

        cabaret.goToNextStep();

        // writeTimeLayerToTecplot(file_output, t,
        //                         cabaret.getU(),
        //                         cabaret.getV(),
        //                         cabaret.getP(),
        //                         grid_xy);
        tecplotWriteZone(t,
                        cabaret.getU(),
                        cabaret.getV(),
                        cabaret.getP(),
                        grid_xy);
        
        a++;
    }

    tecplotCloseFile();
    // file_output.close();

    auto end_time = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);

    std::cout << "Program finished" << std::endl << std::endl;
    std::cout << "Execution time: " << std::fixed << std::setprecision(2) 
              << duration.count() << " seconds" << std::endl;
}