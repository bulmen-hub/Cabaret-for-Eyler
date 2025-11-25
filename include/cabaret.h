#ifndef CABARET_H
#define CABARET_H

#include "side.h"
#include <iostream>

/*
    Класс реализует метод Кабаре для уравнений Эйлера в случае с несжимаемой жидостью, где
    R = [0, L] x [0, L] - рабочая область
    T = [0, T] - рабочее время
    На границе заданы условия непротекания
*/
enum border_mode {
    STATIC,
    PERIODIC
};

class Cabaret
{
private:
    size_t cnt_xy;                          // количество точек по каждому из измерений ортогональной сетки
    double h_xy;                            // шаг по ортогональной сетке
    double h_t;                             // шаг по времени 
    double h_t_2;                           // половинчатый шаг по времени 
    double rho;                             // константная плотность

    std::vector<Side<std::pair<double, double>>> grid_xy;   // ортогональная сетка по пространству
    std::vector<double> grid_t;                             // сетка по времени

    std::vector<Side<double>> layer_u_current;              // n-й слой по u
    std::vector<Side<double>> layer_u_half;                 // n+1/2 слой по u
    std::vector<Side<double>> layer_u_next;                 // n+1-й слой по u

    std::vector<Side<double>> layer_v_current;              // n-й слой по v
    std::vector<Side<double>> layer_v_half;                 // n+1/2 слой по v
    std::vector<Side<double>> layer_v_next;                 // n+1-й слой по v

    std::vector<Side<double>> layer_p_cons;                 // консервативный слой по p
    std::vector<Side<double>> layer_p_stream;               // потоковый слой по p

    const double CFL = 0.3;                 // CFL - число Куранта-Фридрихса-Леви
    double cur_t = 0;                       // Текущее время

    // Методы решения СЛАУ для давления (метод Гаусса-Зейделя и метод сопряженных градиентов)
    void gaussSeidel(std::vector<Side<double>>& coeff, std::vector<Side<double>>& P, std::vector<Side<double>>& RHS);
    void conjugateGradient(std::vector<Side<double>>& coeff, std::vector<Side<double>>& P, std::vector<Side<double>>& RHS);
    // Вспомогательные методы для метода сопряженных градиентов
    void matrixVectorProduct(std::vector<Side<double>>& coeff, std::vector<Side<double>>& x, std::vector<Side<double>>& result);
    double dotProduct(const std::vector<Side<double>>& a, const std::vector<Side<double>>& b);
    double norm(const std::vector<Side<double>>& a);
    // Обнуление слоя
    void zeroize(std::vector<Side<double>>& data);
    // Копирование значений между ячейками
    template<typename Layer>
    void reconcile_faces(Layer& layer, bool periodic_x = false, bool periodic_y = false);
    
    // Граничные функции по u, v и p
    double border_func_u (const std::pair<double, double>);
    double border_func_v (const std::pair<double, double>);
    double border_func_p (const std::pair<double, double>);

    border_mode mode;

public:
    Cabaret(
        int L,
        size_t sz_xy,
        std::vector<Side<std::pair<double, double>>>& xy_grid,
        double (*start_u)(const std::pair<double, double>),
        double (*start_v)(const std::pair<double, double>),
        double rho_0,
        border_mode md
    );
    
    void computeIPhase();
    void computeIIPhase();
    void computeIIIPhase();

    double getH_xy();
    double getH_t();
    std::vector<double>& getGridT();
    std::vector<Side<double>>& getU();
    std::vector<Side<double>>& getV();
    std::vector<Side<double>>& getP();

    void computeTau();                              // Вычисление h_t текущего временного слоя
    void goToNextStep();                            // Переход на следующий шаг
};

#endif