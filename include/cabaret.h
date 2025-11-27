#ifndef CABARET_H
#define CABARET_H

#include "variable2d.h"
#include <vector>
#include <utility>
#include <functional>
#include <cstddef>
#include <iostream>

/*
    Класс реализует метод Кабаре для уравнений Эйлера
    в случае с несжимаемой жидкостью.

    Область:
        R = [ax_, bx_] x [cy_, dy_]

    Временная область:
        T = [0, T]

    На каждой из 4 граней могут быть заданы свои граничные условия.
*/

// режим граничных условий на одной грани
enum class border_mode {
    STATIC,   // жёсткая граница
    PERIODIC  // периодичность
};

// 5-точечный шаблон (центр + 4 соседа) для матрицы уравнения на давление
struct Stencil5 {
    double C = 0.0; // center
    double L = 0.0; // left
    double R = 0.0; // right
    double B = 0.0; // bottom
    double T = 0.0; // top
};

// Основной класс метода Кабаре
class Cabaret
{
public:
    using ScalarVar  = Variable2D<double>;
    using PointVar   = Variable2D<std::pair<double,double>>;
    using StencilVar = Variable2D<Stencil5>;

private:
    // --- Геометрия области ---
    double ax_ = 0.0;   // левая граница по x
    double bx_ = 1.0;   // правая граница по x
    double cy_ = 0.0;   // нижняя граница по y
    double dy_ = 1.0;   // верхняя граница по y

    std::size_t nx_cells_ = 0;  // количество ячеек по x
    std::size_t ny_cells_ = 0;  // количество ячеек по y

    double hx_ = 0.0;   // шаг по x
    double hy_ = 0.0;   // шаг по y

    // --- Параметры задачи ---
    double      tau_  = 0.0;  // текущий шаг по времени
    double      rho0_ = 1.0;  // начальная плотность

    // --- Режимы граничных условий по граням ---
    border_mode left_mode_   = border_mode::PERIODIC;
    border_mode right_mode_  = border_mode::PERIODIC;
    border_mode bottom_mode_ = border_mode::PERIODIC;
    border_mode top_mode_    = border_mode::PERIODIC;

    // --- Временная сетка ---
    std::vector<double> grid_t_;  // t^n

    // --- Геометрия сетки ---
    // Центры ячеек (i+1/2, j+1/2)
    PointVar geom_cc_;   // Location2D::CellCenter

    // Грани по X: (i, j+1/2), i = 0..nx_cells_, j = 0..ny_cells_-1
    // (вертикальные грани, нормаль по x)
    PointVar geom_fx_;   // Location2D::FaceX

    // Грани по Y: (i+1/2, j), i = 0..nx_cells_-1, j = 0..ny_cells_
    // (горизонтальные грани, нормаль по y)
    PointVar geom_fy_;   // Location2D::FaceY

    // --- Физические поля (скорости и давление) ---

    // Скорости в центрах ячеек (консервативные значения)
    ScalarVar u_n_;     // u^n
    ScalarVar u_half_;  // u^{n+1/2}
    ScalarVar u_np1_;   // u^{n+1}

    ScalarVar v_n_;     // v^n
    ScalarVar v_half_;  // v^{n+1/2}
    ScalarVar v_np1_;   // v^{n+1}

    // Скорости на гранях (рабочие поля, реальное расположение задаётся Location2D)
    // FaceX: (i, j+1/2), размер ny_cells_ × (nx_cells_+1)
    ScalarVar u_fx_;    // u на вертикальных гранях
    ScalarVar v_fx_;    // v на вертикальных гранях
    ScalarVar u_fx_prev_;
    ScalarVar v_fx_prev_;

    // FaceY: (i+1/2, j), размер (ny_cells_+1) × nx_cells_
    ScalarVar u_fy_;    // u на горизонтальных гранях
    ScalarVar v_fy_;    // v на горизонтальных гранях
    ScalarVar u_fy_prev_;
    ScalarVar v_fy_prev_;

    // Давление в центрах ячеек (консервативное)
    ScalarVar p_cons_;    // p в центрах (CellCenter)
    ScalarVar p_stream_;  // вспомогательное/потоковое (можно использовать как буфер)

    // Давление на гранях (потоковые значения)
    // FaceX: (i, j+1/2)
    ScalarVar p_fx_;      // давление на вертикальных гранях (Location2D::FaceX)
    // FaceY: (i+1/2, j)
    ScalarVar p_fy_;      // давление на горизонтальных гранях (Location2D::FaceY)

    // --- Для уравнения на давление (Пуассон) ---
    StencilVar A_;       // 5-точечный шаблон коэффициентов
    ScalarVar  rhs_;     // правая часть
    ScalarVar  p_corr_;  // поправка давления, если используется

    // --- ВНУТРЕННИЕ МЕТОДЫ ---

    // Генерация равномерной сетки по центрам ячеек
    void build_uniform_geom_cc();

    // Генерация равномерной сетки по граням FaceX / FaceY
    void build_uniform_geom_faces();

    // Инициализация начальных условий скоростей (в центрах)
    void init_initial_conditions(
        double (*start_u)(const std::pair<double,double>&),
        double (*start_v)(const std::pair<double,double>&));

    // Построение матрицы уравнения на давление (A_)
    void build_poisson_matrix();

    // Построение правой части для уравнения на давление в 1-й фазе
    void build_poisson_rhs_phase1();

    // Построение правой части для уравнения на давление в 3-й фазе
    void build_poisson_rhs_phase3();

    // Решение уравнения на давление (CG реализован во внутреннем .cpp)
    void gauss_seidel_pressure(std::size_t max_iter, double tol); // можно удалить, если не нужен

    // Общая "давленная" фаза: по заданным u,v в центрах
    // строим RHS, решаем Пуассон, считаем p_fx,p_fy и корректируем u,v.
    void pressure_phase_on_centers(ScalarVar &u_center, ScalarVar &v_center);

public:
    // --- КОНСТРУКТОР ---

    // ax, bx, cy, dy     - границы области [ax, bx] x [cy, dy]
    // nx_cells, ny_cells - количество ячеек по x и y
    // start_u, start_v   - начальные условия для скоростей (по координате)
    // rho0               - начальная плотность
    // режимы по 4 граням: left, right, bottom, top
    Cabaret(
        double ax, double bx,
        double cy, double dy,
        std::size_t nx_cells,
        std::size_t ny_cells,
        double (*start_u)(const std::pair<double,double>&),
        double (*start_v)(const std::pair<double,double>&),
        double rho0,
        border_mode left_mode,
        border_mode right_mode,
        border_mode bottom_mode,
        border_mode top_mode
    );

    // --- Основные фазы метода Кабаре ---
    void computeIPhase();    // Первая фаза
    void computeIIPhase();   // Вторая фаза
    void computeIIIPhase();  // Третья фаза

    // --- Временной шаг ---
    void computeTau();   // Вычисление tau_ для текущего шага (по CFL и т.п.)
    void goToNextStep(); // Переход на следующий временной слой (сдвиг n -> n+1)

    // --- Геттеры для параметров сетки и области ---

    double ax() const { return ax_; }
    double bx() const { return bx_; }
    double cy() const { return cy_; }
    double dy() const { return dy_; }

    std::size_t nx_cells() const { return nx_cells_; }
    std::size_t ny_cells() const { return ny_cells_; }

    double getHx() const { return hx_; }
    double getHy() const { return hy_; }
    double getTau() const { return tau_; }

    // для совместимости, если где-то ожидается "один h":
    double getH_xy() const { return hx_; }

    // =====================
    //      GEOMETRY
    // =====================
    std::size_t nx() const { return nx_cells_; }
    std::size_t ny() const { return ny_cells_; }

    double x_min() const { return ax_; }
    double x_max() const { return bx_; }
    double y_min() const { return cy_; }
    double y_max() const { return dy_; }

    double hx() const { return hx_; }
    double hy() const { return hy_; }

    // =====================
    //      CENTER FIELDS
    // =====================
    // u^{n+1}, v^{n+1} — текущие скорости в центрах
    const ScalarVar& u_center() const { return u_np1_; }
    const ScalarVar& v_center() const { return v_np1_; }

    // давление в центрах
    const ScalarVar& p_center() const { return p_cons_; }

    // =====================
    //      FACE FIELDS
    // =====================
    // потоковые скорости u на гранях X и Y
    const ScalarVar& u_face_x() const { return u_fx_; }
    const ScalarVar& u_face_y() const { return u_fy_; }

    // потоковые скорости v на гранях X и Y
    const ScalarVar& v_face_x() const { return v_fx_; }
    const ScalarVar& v_face_y() const { return v_fy_; }

    // =====================
    //      ACCESS TO OLD FIELDS (optional)
    // =====================
    // если понадобится для дебага лимитеров:
    const ScalarVar& u_face_x_prev() const { return u_fx_prev_; }
    const ScalarVar& u_face_y_prev() const { return u_fy_prev_; }
    const ScalarVar& v_face_x_prev() const { return v_fx_prev_; }
    const ScalarVar& v_face_y_prev() const { return v_fy_prev_; }

    // --- Доступ к текущим полям (центры ячеек) ---

    const ScalarVar& getU() const { return u_n_; }
    ScalarVar&       getU()       { return u_n_; }

    const ScalarVar& getV() const { return v_n_; }
    ScalarVar&       getV()       { return v_n_; }

    const ScalarVar& getP() const { return p_cons_; }
    ScalarVar&       getP()       { return p_cons_; }

    // Геометрия центров ячеек
    const PointVar& getGeomCC() const { return geom_cc_; }
    PointVar&       getGeomCC()       { return geom_cc_; }

    // Геометрия граней
    const PointVar& getGeomFX() const { return geom_fx_; }
    PointVar&       getGeomFX()       { return geom_fx_; }

    const PointVar& getGeomFY() const { return geom_fy_; }
    PointVar&       getGeomFY()       { return geom_fy_; }

    // --- Режимы граничных условий (если понадобится где-то снаружи) ---
    border_mode leftMode()   const { return left_mode_; }
    border_mode rightMode()  const { return right_mode_; }
    border_mode bottomMode() const { return bottom_mode_; }
    border_mode topMode()    const { return top_mode_; }

    // --- Граничная функция для давления (реализуется в functions.h) ---
    double border_func_p(const std::pair<double, double>& pos);
};

#endif // CABARET_H