#include "../include/main.h"
#include <chrono>
#include <iomanip>

int main() {
    using clock = std::chrono::high_resolution_clock;
    auto start_time = clock::now();

    // --- Инициализация схемы CABARET ---
    Cabaret cabaret(
        X_MIN, X_MAX,
        Y_MIN, Y_MAX,
        NX, NY,
        start_u,
        start_v,
        RHO_0,
        border_mode::PERIODIC, // left
        border_mode::PERIODIC, // right
        border_mode::PERIODIC, // bottom
        border_mode::PERIODIC // top
    );

    std::cout << "Cabaret initialized" << std::endl;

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

    double t = 0.0;
    int step = 0;

    // Начальный слой
    tecplotWriteZone(t, cabaret);

    while (t < T) {
        cabaret.computeTau();
        double h_t = cabaret.getTau();
        t += h_t;
        ++step;

        std::cout << "Step " << step << ", t = " << t << std::endl;

        // === Фаза I ===
        cabaret.computeIPhase();
        // === Фаза II ===
        cabaret.computeIIPhase();
        // === Фаза III ===
        cabaret.computeIIIPhase();

        // Переход к следующему шагу: сдвиг слоёв и потоков
        cabaret.goToNextStep();

        // Запись в файл
        tecplotWriteZone(t, cabaret);
    }

    tecplotCloseFile();

    auto end_time = clock::now();
    auto duration =
        std::chrono::duration_cast<std::chrono::duration<double>>(end_time - start_time);

    std::cout << "Program finished\n";
    std::cout << "Execution time: " << std::fixed << std::setprecision(2)
              << duration.count() << " seconds\n";

    return 0;
}