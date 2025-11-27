#include "../include/cabaret.h"
#include <cmath>
#include <algorithm>
#include <cstddef>
#include <cassert>

const double CABARET_CFL = 0.5;

// =======================
//   ВСПОМОГАТЕЛЬНЫЕ ФУНКЦИИ ДЛЯ CG (ВНУТРЕННИЕ, НЕ В ХЕДЕРЕ)
// =======================

namespace
{
    // Умножение матрицы A (в виде 5-точечного шаблона) на вектор P: Ap = A * P
    void matrixVectorProduct(
        const Cabaret::StencilVar& A,
        const Cabaret::ScalarVar&  P,
        Cabaret::ScalarVar&        Ap,
        std::size_t nx, std::size_t ny)
    {
        const auto &Adata  = A.data();
        const auto &Pdata  = P.data();
        auto       &Apdata = Ap.data();

        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                const Stencil5& st = Adata(j, i);

                // индексы соседей с "зажатыми" границами
                std::size_t iL = (i == 0)      ? 0      : i - 1;
                std::size_t iR = (i == nx - 1) ? nx - 1 : i + 1;
                std::size_t jB = (j == 0)      ? 0      : j - 1;
                std::size_t jT = (j == ny - 1) ? ny - 1 : j + 1;

                double pC = Pdata(j, i);
                double pL = Pdata(j, iL);
                double pR = Pdata(j, iR);
                double pB = Pdata(jB, i);
                double pT = Pdata(jT, i);

                Apdata(j, i) =
                    st.C * pC +
                    st.L * pL +
                    st.R * pR +
                    st.B * pB +
                    st.T * pT;
            }
        }
    }

    // Скалярное произведение двух полей
    double dotProduct(
        const Cabaret::ScalarVar& a,
        const Cabaret::ScalarVar& b,
        std::size_t nx, std::size_t ny)
    {
        const auto &adata = a.data();
        const auto &bdata = b.data();

        double sum = 0.0;
        for (std::size_t j = 0; j < ny; ++j)
            for (std::size_t i = 0; i < nx; ++i)
                sum += adata(j, i) * bdata(j, i);
        return sum;
    }

    // Норма
    double norm(
        const Cabaret::ScalarVar& a,
        std::size_t nx, std::size_t ny)
    {
        return std::sqrt(dotProduct(a, a, nx, ny));
    }

    // Метод сопряжённых градиентов: решает A * P = RHS
    void conjugateGradient(
        const Cabaret::StencilVar& A,
        Cabaret::ScalarVar&        P,
        const Cabaret::ScalarVar&  RHS,
        std::size_t nx, std::size_t ny,
        double eps = 1e-10,
        std::size_t max_iterations = 100000)
    {
        Cabaret::ScalarVar r("r",   Location2D::CellCenter, ny, nx);
        Cabaret::ScalarVar p("p",   Location2D::CellCenter, ny, nx);
        Cabaret::ScalarVar Ap("Ap", Location2D::CellCenter, ny, nx);

        auto &rdata  = r.data();
        auto &pdata  = p.data();
        auto &Apdata = Ap.data();
        auto &Pdata  = P.data();
        const auto &Rdata = RHS.data();

        // r0 = RHS - A*P0
        matrixVectorProduct(A, P, Ap, nx, ny);
        for (std::size_t j = 0; j < ny; ++j) {
            for (std::size_t i = 0; i < nx; ++i) {
                double ri = Rdata(j, i) - Apdata(j, i);
                rdata(j, i) = ri;
                pdata(j, i) = ri;
            }
        }

        double r_norm = norm(r, nx, ny);
        if (r_norm < eps)
            return;

        double r_norm_initial = r_norm;
        std::size_t iteration = 0;

        do {
            // Ap = A * p
            matrixVectorProduct(A, p, Ap, nx, ny);

            double pAp = dotProduct(p, Ap, nx, ny);
            if (std::abs(pAp) < 1e-15)
                break; // защита от деления на 0

            double rr    = dotProduct(r, r, nx, ny);
            double alpha = rr / pAp;

            // P = P + alpha * p
            // r = r - alpha * Ap
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t i = 0; i < nx; ++i) {
                    Pdata(j, i)  += alpha * pdata(j, i);
                    rdata(j, i)  -= alpha * Apdata(j, i);
                }
            }

            double r_norm_new = norm(r, nx, ny);
            if (r_norm_new < eps * r_norm_initial)
                break;

            double beta = (r_norm_new * r_norm_new) / (r_norm * r_norm);

            // p = r + beta * p
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t i = 0; i < nx; ++i) {
                    pdata(j, i) = rdata(j, i) + beta * pdata(j, i);
                }
            }

            r_norm = r_norm_new;
            ++iteration;

        } while (iteration < max_iterations);
    }
} // namespace

// =======================
//   КОНСТРУКТОР
// =======================

Cabaret::Cabaret(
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
)
    : ax_(ax)
    , bx_(bx)
    , cy_(cy)
    , dy_(dy)
    , nx_cells_(nx_cells)
    , ny_cells_(ny_cells)
    , hx_((bx - ax) / static_cast<double>(nx_cells))
    , hy_((dy - cy) / static_cast<double>(ny_cells))
    , tau_(0.0)
    , rho0_(rho0)
    , left_mode_(left_mode)
    , right_mode_(right_mode)
    , bottom_mode_(bottom_mode)
    , top_mode_(top_mode)
    // геометрия: центры
    , geom_cc_("geom_cc", Location2D::CellCenter, ny_cells_, nx_cells_)
    // геометрия: грани
    , geom_fx_("geom_fx", Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , geom_fy_("geom_fy", Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    // скорости в центрах
    , u_n_   ("u_n",    Location2D::CellCenter, ny_cells_, nx_cells_)
    , u_half_("u_half", Location2D::CellCenter, ny_cells_, nx_cells_)
    , u_np1_ ("u_np1",  Location2D::CellCenter, ny_cells_, nx_cells_)
    , v_n_   ("v_n",    Location2D::CellCenter, ny_cells_, nx_cells_)
    , v_half_("v_half", Location2D::CellCenter, ny_cells_, nx_cells_)
    , v_np1_ ("v_np1",  Location2D::CellCenter, ny_cells_, nx_cells_)
    // скорости на гранях
    , u_fx_     ("u_fx",      Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , v_fx_     ("v_fx",      Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , u_fy_     ("u_fy",      Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    , v_fy_     ("v_fy",      Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    , u_fx_prev_("u_fx_prev", Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , v_fx_prev_("v_fx_prev", Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , u_fy_prev_("u_fy_prev", Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    , v_fy_prev_("v_fy_prev", Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    // давление
    , p_cons_  ("p_cons",   Location2D::CellCenter, ny_cells_, nx_cells_)
    , p_stream_("p_stream", Location2D::CellCenter, ny_cells_, nx_cells_)
    // давление на гранях
    , p_fx_("p_fx", Location2D::FaceX, ny_cells_, nx_cells_ + 1)
    , p_fy_("p_fy", Location2D::FaceY, ny_cells_ + 1, nx_cells_)
    // Пуассон
    , A_     ("A",      Location2D::CellCenter, ny_cells_, nx_cells_)
    , rhs_   ("rhs",    Location2D::CellCenter, ny_cells_, nx_cells_)
    , p_corr_("p_corr", Location2D::CellCenter, ny_cells_, nx_cells_)
{
    // начальное время
    grid_t_.clear();
    grid_t_.push_back(0.0);

    // Генерация геометрии
    build_uniform_geom_cc();
    build_uniform_geom_faces();

    // Начальные условия
    init_initial_conditions(start_u, start_v);

    u_fx_prev_ = u_fx_;
    v_fx_prev_ = v_fx_;
    u_fy_prev_ = u_fy_;
    v_fy_prev_ = v_fy_;

    // Стартовое давление = 0
    auto &pcc = p_cons_.data();
    auto &ps  = p_stream_.data();
    for (std::size_t j = 0; j < ny_cells_; ++j)
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            pcc(j,i) = 0.0;
            ps(j,i)  = 0.0;
        }

    // Давление на гранях = 0
    auto &pfx = p_fx_.data();
    auto &pfy = p_fy_.data();
    for (std::size_t j = 0; j < ny_cells_; ++j)
        for (std::size_t i = 0; i < nx_cells_ + 1; ++i)
            pfx(j, i) = 0.0;

    for (std::size_t j = 0; j < ny_cells_ + 1; ++j)
        for (std::size_t i = 0; i < nx_cells_; ++i)
            pfy(j, i) = 0.0;

    // Строим матрицу Пуассона
    build_poisson_matrix();

    // Вычисляем первый шаг по времени
    computeTau();
}

// =======================
//   ГЕНЕРАЦИЯ СЕТКИ: ЦЕНТРЫ
// =======================

void Cabaret::build_uniform_geom_cc()
{
    auto &g = geom_cc_.data();
    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            double x = ax_ + (static_cast<double>(i) + 0.5) * hx_;
            double y = cy_ + (static_cast<double>(j) + 0.5) * hy_;
            g(j,i) = {x, y};
        }
    }
}

// =======================
//   ГЕНЕРАЦИЯ СЕТКИ: ГРАНИ
// =======================

void Cabaret::build_uniform_geom_faces()
{
    auto &gFx = geom_fx_.data();
    auto &gFy = geom_fy_.data();

    // FaceX: (i, j+1/2), i = 0..nx_cells_, j = 0..ny_cells_-1
    for (std::size_t j = 0; j < ny_cells_; ++j) {
        double y = cy_ + (static_cast<double>(j) + 0.5) * hy_;   // тот же y, что и у центров
        for (std::size_t i = 0; i < nx_cells_ + 1; ++i) {
            double x = ax_ + static_cast<double>(i) * hx_;       // целые узлы по x
            gFx(j, i) = {x, y};
        }
    }

    // FaceY: (i+1/2, j), i = 0..nx_cells_-1, j = 0..ny_cells_
    for (std::size_t j = 0; j < ny_cells_ + 1; ++j) {
        double y = cy_ + static_cast<double>(j) * hy_;           // целые узлы по y
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            double x = ax_ + (static_cast<double>(i) + 0.5) * hx_; // как центры по x
            gFy(j, i) = {x, y};
        }
    }
}

// =======================
//   НАЧАЛЬНЫЕ УСЛОВИЯ
// =======================

void Cabaret::init_initial_conditions(
    double (*start_u)(const std::pair<double,double>&),
    double (*start_v)(const std::pair<double,double>&))
{
    auto &geomCC = geom_cc_.data();
    auto &geomFx = geom_fx_.data();
    auto &geomFy = geom_fy_.data();

    auto &u_n    = u_n_.data();
    auto &u_half = u_half_.data();
    auto &u_np1  = u_np1_.data();

    auto &v_n    = v_n_.data();
    auto &v_half = v_half_.data();
    auto &v_np1  = v_np1_.data();

    auto &u_fx   = u_fx_.data();
    auto &v_fx   = v_fx_.data();
    auto &u_fy   = u_fy_.data();
    auto &v_fy   = v_fy_.data();

    // Центры
    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            const auto &pos = geomCC(j, i);

            double u0 = start_u ? start_u(pos) : 0.0;
            double v0 = start_v ? start_v(pos) : 0.0;

            u_n(j,i)    = u0;
            u_half(j,i) = u0;
            u_np1(j,i)  = u0;

            v_n(j,i)    = v0;
            v_half(j,i) = v0;
            v_np1(j,i)  = v0;
        }
    }

    // FaceX: (i, j+1/2)
    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_ + 1; ++i) {
            const auto &pos = geomFx(j, i);
            double u0 = start_u ? start_u(pos) : 0.0;
            double v0 = start_v ? start_v(pos) : 0.0;
            u_fx(j,i) = u0;
            v_fx(j,i) = v0;
        }
    }

    // FaceY: (i+1/2, j)
    for (std::size_t j = 0; j < ny_cells_ + 1; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            const auto &pos = geomFy(j, i);
            double u0 = start_u ? start_u(pos) : 0.0;
            double v0 = start_v ? start_v(pos) : 0.0;
            u_fy(j,i) = u0;
            v_fy(j,i) = v0;
        }
    }
}

// =======================
//   МАТРИЦА ПУАССОНА
// =======================

void Cabaret::build_poisson_matrix()
{
    double inv_hx2 = 1.0 / (hx_ * hx_);
    double inv_hy2 = 1.0 / (hy_ * hy_);

    auto &Adata = A_.data();

    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            Stencil5 st;

            bool is_left   = (i == 0);
            bool is_right  = (i == nx_cells_ - 1);
            bool is_bottom = (j == 0);
            bool is_top    = (j == ny_cells_ - 1);

            if (is_left || is_right || is_bottom || is_top) {
                // Dirichlet: p = 0 на границе
                st.C = 1.0;
                st.L = st.R = st.B = st.T = 0.0;
            } else {
                st.C = -2.0 * (inv_hx2 + inv_hy2);
                st.L =  inv_hx2;
                st.R =  inv_hx2;
                st.B =  inv_hy2;
                st.T =  inv_hy2;
            }

            Adata(j, i) = st;
        }
    }
}

// =======================
//   RHS ДЛЯ УРАВНЕНИЯ НА ДАВЛЕНИЕ: ФАЗА I
// =======================

void Cabaret::build_poisson_rhs_phase1()
{
    // Пока базовая версия: rhs = -(rho / tau) div(u_half) в центрах
    double inv_2hx = 1.0 / (2.0 * hx_);
    double inv_2hy = 1.0 / (2.0 * hy_);
    double factor  = -rho0_ / std::max(tau_, 1e-12);

    auto &rhs   = rhs_.data();
    auto &u_h   = u_half_.data();
    auto &v_h   = v_half_.data();

    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {

            bool left_edge   = (i == 0);
            bool right_edge  = (i == nx_cells_ - 1);
            bool bottom_edge = (j == 0);
            bool top_edge    = (j == ny_cells_ - 1);

            if (left_edge || right_edge || bottom_edge || top_edge) {
                rhs(j, i) = 0.0;
                continue;
            }

            std::size_t iL = i - 1;
            std::size_t iR = i + 1;
            std::size_t jB = j - 1;
            std::size_t jT = j + 1;

            double du_dx = (u_h(j, iR) - u_h(j, iL)) * inv_2hx;
            double dv_dy = (v_h(jT, i) - v_h(jB, i)) * inv_2hy;

            rhs(j, i) = factor * (du_dx + dv_dy);
        }
    }
}

// =======================
//   RHS ДЛЯ УРАВНЕНИЯ НА ДАВЛЕНИЕ: ФАЗА III
// =======================

void Cabaret::build_poisson_rhs_phase3()
{
    // Аналогично Phase1, но на поле u_np1/v_np1
    double inv_2hx = 1.0 / (2.0 * hx_);
    double inv_2hy = 1.0 / (2.0 * hy_);
    double factor  = -rho0_ / std::max(tau_, 1e-12);

    auto &rhs  = rhs_.data();
    auto &u_p1 = u_np1_.data();
    auto &v_p1 = v_np1_.data();

    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {

            bool left_edge   = (i == 0);
            bool right_edge  = (i == nx_cells_ - 1);
            bool bottom_edge = (j == 0);
            bool top_edge    = (j == ny_cells_ - 1);

            if (left_edge || right_edge || bottom_edge || top_edge) {
                rhs(j, i) = 0.0;
                continue;
            }

            std::size_t iL = i - 1;
            std::size_t iR = i + 1;
            std::size_t jB = j - 1;
            std::size_t jT = j + 1;

            double du_dx = (u_p1(j, iR) - u_p1(j, iL)) * inv_2hx;
            double dv_dy = (v_p1(jT, i) - v_p1(jB, i)) * inv_2hy;

            rhs(j, i) = factor * (du_dx + dv_dy);
        }
    }
}

// =======================
//   ФАЗА ДАВЛЕНИЯ ПО ЦЕНТРАМ
// =======================

void Cabaret::pressure_phase_on_centers(ScalarVar &u_center, ScalarVar &v_center)
{
    const std::size_t nx = nx_cells_;
    const std::size_t ny = ny_cells_;

    auto &u_cc = u_center.data();
    auto &v_cc = v_center.data();

    auto &p_cc = p_cons_.data();
    auto &rhs  = rhs_.data();

    auto &p_fx = p_fx_.data();
    auto &p_fy = p_fy_.data();

    const double h_xy    = std::min(hx_, hy_);
    const double dt      = tau_;
    const double dt_half = 0.5 * dt;
    const double inv_2hx = 1.0 / (2.0 * hx_);
    const double inv_2hy = 1.0 / (2.0 * hy_);
    const double inv_rho = 1.0 / rho0_;

    // ===== 1. RHS для давления из div u_center, v_center =====
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {

            bool is_left   = (i == 0);
            bool is_right  = (i == nx - 1);
            bool is_bottom = (j == 0);
            bool is_top    = (j == ny - 1);

            if (is_left || is_right || is_bottom || is_top) {
                rhs(j, i) = 0.0;
                continue;
            }

            std::size_t iL = i - 1;
            std::size_t iR = i + 1;
            std::size_t jB = j - 1;
            std::size_t jT = j + 1;

            double du_dx = (u_cc(j, iR) - u_cc(j, iL)) * inv_2hx;
            double dv_dy = (v_cc(jT, i) - v_cc(jB, i)) * inv_2hy;

            rhs(j, i) = -rho0_ * (du_dx + dv_dy) / std::max(dt, 1e-12);
        }
    }

    // ===== 2. Решаем Пуассон: A * p_cons_ = rhs =====
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
            p_cc(j,i) = 0.0;

    conjugateGradient(A_, p_cons_, rhs_, nx_cells_, ny_cells_);

    // ===== 3. Строим p_fx_, p_fy_ (avg1/avg2/avg4) =====
    border_mode mode =
        (left_mode_   == border_mode::PERIODIC &&
         right_mode_  == border_mode::PERIODIC &&
         bottom_mode_ == border_mode::PERIODIC &&
         top_mode_    == border_mode::PERIODIC)
        ? border_mode::PERIODIC
        : border_mode::STATIC;

    auto avg4 = [&](int i1, int j1,
                    int i2, int j2,
                    int i3, int j3,
                    int i4, int j4) -> double
    {
        double sum = 0.0;
        int cnt = 0;

        auto add = [&](int ii, int jj) {
            if (mode == border_mode::PERIODIC) {
                int nyi = static_cast<int>(ny);
                int nxi = static_cast<int>(nx);
                ii = (ii % nyi + nyi) % nyi;
                jj = (jj % nxi + nxi) % nxi;
                sum += p_cc(ii, jj);
                ++cnt;
            } else {
                if (ii >= 0 && ii < static_cast<int>(ny) &&
                    jj >= 0 && jj < static_cast<int>(nx)) {
                    sum += p_cc(ii, jj);
                    ++cnt;
                }
            }
        };

        if (i1 >= 0 && j1 >= 0) add(i1, j1);
        if (i2 >= 0 && j2 >= 0) add(i2, j2);
        if (i3 >= 0 && j3 >= 0) add(i3, j3);
        if (i4 >= 0 && j4 >= 0) add(i4, j4);

        return cnt ? sum / double(cnt) : 0.0;
    };

    auto avg2 = [&](int i1, int j1,
                    int i2, int j2) -> double {
        return avg4(i1, j1, i2, j2, -1, -1, -1, -1);
    };

    auto avg1 = [&](int i, int j) -> double {
        return avg4(i, j, -1, -1, -1, -1, -1, -1);
    };

    auto set_pressure = [&](int i, int j)
    {
        bool left_edge   = (j == 0);
        bool right_edge  = (j == static_cast<int>(nx) - 1);
        bool bottom_edge = (i == 0);
        bool top_edge    = (i == static_cast<int>(ny) - 1);

        if (mode == border_mode::PERIODIC) {
            int nyi = static_cast<int>(ny);
            int nxi = static_cast<int>(nx);
            int im1 = (i - 1 + nyi) % nyi;
            int ip1 = (i + 1) % nyi;
            int jm1 = (j - 1 + nxi) % nxi;
            int jp1 = (j + 1) % nxi;

            p_fx(i, j)   = avg4(im1, jm1, i, jm1, im1, j, i, j);       // Lx
            p_fx(i, j+1) = avg4(im1, j,   i, j,   i, jp1, im1, jp1);   // Rx
            p_fy(i,   j) = avg4(i, jm1, ip1, jm1, ip1, j, i, j);       // Ly
            p_fy(i+1, j) = avg4(i, j,   ip1, j,   ip1, jp1, i, jp1);   // Ry
        } else {
            double Lx = left_edge
                ? ((bottom_edge || top_edge) ? avg1(i, j) : avg2(i - 1, j, i, j))
                :  avg4(i - 1, j - 1, i, j - 1, i - 1, j, i, j);

            double Rx = right_edge
                ? ((bottom_edge || top_edge) ? avg1(i, j) : avg2(i - 1, j, i, j))
                :  avg4(i - 1, j, i, j, i - 1, j + 1, i, j + 1);

            double Ly = bottom_edge
                ? ((left_edge || right_edge) ? avg1(i, j) : avg2(i, j, i + 1, j))
                :  avg4(i, j - 1, i + 1, j - 1, i, j, i + 1, j);

            double Ry = top_edge
                ? ((left_edge || right_edge) ? avg1(i, j) : avg2(i, j, i, j + 1))
                :  avg4(i, j, i + 1, j, i, j + 1, i + 1, j + 1);

            p_fx(i, j)   = Lx;
            p_fx(i, j+1) = Rx;
            p_fy(i,   j) = Ly;
            p_fy(i+1, j) = Ry;
        }
    };

    for (int i = 0; i < static_cast<int>(ny); ++i)
        for (int j = 0; j < static_cast<int>(nx); ++j)
            set_pressure(i, j);

    // ===== 4. Коррекция переданных u_center,v_center потоковым давлением =====
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            double pLx = p_fx(j,   i);
            double pRx = p_fx(j,   i+1);
            double pLy = p_fy(j,   i);
            double pRy = p_fy(j+1, i);

            double corr_u = ((pRx + pRy) - (pLx + pLy)) / (2.0 * h_xy);
            double corr_v = ((pRy + pLy) - (pRx + pLx)) / (2.0 * h_xy);

            u_cc(j, i) -= dt_half * inv_rho * corr_u;
            v_cc(j, i) -= dt_half * inv_rho * corr_v;
        }
    }
}

// =======================
//   ПЕРВАЯ ФАЗА CABARET
// =======================

void Cabaret::computeIPhase()
{
    const std::size_t nx = nx_cells_;
    const std::size_t ny = ny_cells_;

    auto &u_cur_cc   = u_n_.data();     // u^n
    auto &v_cur_cc   = v_n_.data();
    auto &u_half_cc  = u_half_.data();  // u^{n+1/2}
    auto &v_half_cc  = v_half_.data();

    auto &u_fx = u_fx_.data();
    auto &v_fx = v_fx_.data();
    auto &u_fy = u_fy_.data();
    auto &v_fy = v_fy_.data();

    const double h_xy    = std::min(hx_, hy_);
    const double dt      = tau_;
    const double dt_half = 0.5 * dt;

    // ===== 1. Конвективный полушаг в центрах (как раньше) =====
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {

            double uC = u_cur_cc(j, i);
            double vC = v_cur_cc(j, i);

            double uLx = u_fx(j, i);
            double uRx = u_fx(j, i+1);
            double vLx = v_fx(j, i);
            double vRx = v_fx(j, i+1);

            double uLy = u_fy(j,   i);
            double uRy = u_fy(j+1, i);
            double vLy = v_fy(j,   i);
            double vRy = v_fy(j+1, i);

            u_half_cc(j, i) = uC - dt_half / h_xy * (
                  (uRx * uRx - uLx * uLx)
                + (uRy * vRy - uLy * vLy)
            );

            v_half_cc(j, i) = vC - dt_half / h_xy * (
                  (uRx * vRx - uLx * vLx)
                + (vRy * vRy - vLy * vLy)
            );
        }
    }

    // ===== 2. Давленная часть: одна и та же для I и III фаз =====
    pressure_phase_on_centers(u_half_, v_half_);

    // На выходе:
    //  u_half_, v_half_ — u^{n+1/2} в центрах (после давления),
    //  p_cons_          — давление фазы I,
    //  p_fx_, p_fy_     — потоковое давление на гранях.
}

// =======================
//   ВТОРАЯ ФАЗА CABARET
// =======================

void Cabaret::computeIIPhase()
{
    const std::size_t nx = nx_cells_;
    const std::size_t ny = ny_cells_;

    auto &u_cur_cc  = u_n_.data();      // u^n
    auto &v_cur_cc  = v_n_.data();
    auto &u_half_cc = u_half_.data();   // u^{n+1/2}
    auto &v_half_cc = v_half_.data();
    auto &u_next_cc = u_np1_.data();    // u^{n+1}
    auto &v_next_cc = v_np1_.data();

    auto &u_fx      = u_fx_.data();
    auto &v_fx      = v_fx_.data();
    auto &u_fy      = u_fy_.data();
    auto &v_fy      = v_fy_.data();

    auto &u_fx_prev = u_fx_prev_.data();
    auto &v_fx_prev = v_fx_prev_.data();
    auto &u_fy_prev = u_fy_prev_.data();
    auto &v_fy_prev = v_fy_prev_.data();

    auto &p_cc      = p_cons_.data();
    auto &rhs       = rhs_.data();

    const double dt       = tau_;
    const double dt_half  = 0.5 * dt;
    const double h_xy     = std::min(hx_, hy_);
    const double inv_hx   = 1.0 / hx_;
    const double inv_hy   = 1.0 / hy_;
    const double inv_rho  = 1.0 / rho0_;
    const double eps      = 1e-9;

    auto wrap_i = [&](int i) -> int {
        if (left_mode_ == border_mode::PERIODIC &&
            right_mode_ == border_mode::PERIODIC) {
            int n = static_cast<int>(nx);
            i %= n;
            if (i < 0) i += n;
            return i;
        }
        if (i < 0) return 0;
        if (i >= static_cast<int>(nx)) return static_cast<int>(nx - 1);
        return i;
    };

    auto wrap_j = [&](int j) -> int {
        if (bottom_mode_ == border_mode::PERIODIC &&
            top_mode_    == border_mode::PERIODIC) {
            int n = static_cast<int>(ny);
            j %= n;
            if (j < 0) j += n;
            return j;
        }
        if (j < 0) return 0;
        if (j >= static_cast<int>(ny)) return static_cast<int>(ny - 1);
        return j;
    };

    auto same_sign = [&](double a, double b) {
        return (a > 0.0 && b > 0.0) || (a < 0.0 && b < 0.0);
    };

    auto clamp_value = [](double &val, double vmin, double vmax) {
        if (val < vmin) val = vmin;
        else if (val > vmax) val = vmax;
    };

    // =========================
    // 1. Переносим центровые скорости на новый слой
    // =========================
    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i) {
            u_next_cc(j,i) = u_half_cc(j,i);
            v_next_cc(j,i) = v_half_cc(j,i);
        }

    // =========================
    // 2. Реконструкция потоков на гранях (используем *_prev_)
    // =========================

    // FaceX: (j, i_face), между (j, i_face-1) и (j, i_face)
    for (std::size_t j = 0; j < ny; ++j) {
        int jj = static_cast<int>(j);
        for (std::size_t i_face = 0; i_face < nx + 1; ++i_face) {
            int ifc = static_cast<int>(i_face);
            int iL  = wrap_i(ifc - 1);
            int iR  = wrap_i(ifc);

            double uL = u_half_cc(jj, iL);
            double uR = u_half_cc(jj, iR);
            double vL = v_half_cc(jj, iL);
            double vR = v_half_cc(jj, iR);

            double u_old = u_fx_prev(j, i_face);
            double v_old = v_fx_prev(j, i_face);

            double u_new, v_new;

            if (same_sign(uL, uR) && std::abs(uL) > eps && std::abs(uR) > eps) {
                if (uL > 0.0) {
                    u_new = 2.0 * uL - u_old;
                    v_new = 2.0 * vL - v_old;
                } else {
                    u_new = 2.0 * uR - u_old;
                    v_new = 2.0 * vR - v_old;
                }
            } else {
                u_new = 0.5 * (uL + uR);
                v_new = 0.5 * (vL + vR);
            }

            u_fx(j, i_face) = u_new;
            v_fx(j, i_face) = v_new;
        }
    }

    // FaceY: (j_face, i), между (j_face-1, i) и (j_face, i)
    for (std::size_t j_face = 0; j_face < ny + 1; ++j_face) {
        int jf = static_cast<int>(j_face);
        for (std::size_t i = 0; i < nx; ++i) {
            int ii = static_cast<int>(i);
            int jB = wrap_j(jf - 1);
            int jT = wrap_j(jf);

            double uB = u_half_cc(jB, ii);
            double uT = u_half_cc(jT, ii);
            double vB = v_half_cc(jB, ii);
            double vT = v_half_cc(jT, ii);

            double u_old = u_fy_prev(j_face, i);
            double v_old = v_fy_prev(j_face, i);

            double u_new, v_new;

            if (same_sign(vB, vT) && std::abs(vB) > eps && std::abs(vT) > eps) {
                if (vB > 0.0) {
                    u_new = 2.0 * uB - u_old;
                    v_new = 2.0 * vB - v_old;
                } else {
                    u_new = 2.0 * uT - u_old;
                    v_new = 2.0 * vT - v_old;
                }
            } else {
                u_new = 0.5 * (uB + uT);
                v_new = 0.5 * (vB + vT);
            }

            u_fy(j_face, i) = u_new;
            v_fy(j_face, i) = v_new;
        }
    }

    // =========================
    // 2.2. Лимитеры Q_UC / Q_VC и clamp вокруг каждой ячейки
    // =========================

    for (std::size_t j = 0; j < ny; ++j) {
        int jj = static_cast<int>(j);
        for (std::size_t i = 0; i < nx; ++i) {
            int ii = static_cast<int>(i);

            // старые face-значения вокруг ячейки
            double uL_old = u_fx_prev(j, i);
            double uR_old = u_fx_prev(j, i+1);
            double vL_old = v_fx_prev(j, i);
            double vR_old = v_fx_prev(j, i+1);

            double uB_old = u_fy_prev(j,   i);
            double uT_old = u_fy_prev(j+1, i);
            double vB_old = v_fy_prev(j,   i);
            double vT_old = v_fy_prev(j+1, i);

            double u_center_half = u_half_cc(jj, ii);
            double v_center_half = v_half_cc(jj, ii);
            double u_center_cur  = u_cur_cc(jj, ii);
            double v_center_cur  = v_cur_cc(jj, ii);

            double Q_UC = (u_center_half - u_center_cur) / dt_half
                        + 0.5 * (uL_old + uR_old) * (uR_old - uL_old) / h_xy;

            double Q_VC = (v_center_half - v_center_cur) / dt_half
                        + 0.5 * (vL_old + vR_old) * (vR_old - vL_old) / h_xy;

            double u_max = std::max({
                                u_center_cur,
                                u_center_half,
                                uL_old, uR_old,
                                uB_old, uT_old
                            }) + dt * Q_UC;

            double u_min = std::min({
                                u_center_cur,
                                u_center_half,
                                uL_old, uR_old,
                                uB_old, uT_old
                            }) + dt * Q_UC;

            double v_max = std::max({
                                v_center_cur,
                                v_center_half,
                                vL_old, vR_old,
                                vB_old, vT_old
                            }) + dt * Q_VC;

            double v_min = std::min({
                                v_center_cur,
                                v_center_half,
                                vL_old, vR_old,
                                vB_old, vT_old
                            }) + dt * Q_VC;

            // ограничиваем новые face-значения вокруг ячейки (j,i)
            // X-faces
            clamp_value(u_fx(j, i),   u_min, u_max);
            clamp_value(u_fx(j, i+1), u_min, u_max);
            clamp_value(v_fx(j, i),   v_min, v_max);
            clamp_value(v_fx(j, i+1), v_min, v_max);

            // Y-faces
            clamp_value(u_fy(j,   i), u_min, u_max);
            clamp_value(u_fy(j+1, i), u_min, u_max);
            clamp_value(v_fy(j,   i), v_min, v_max);
            clamp_value(v_fy(j+1, i), v_min, v_max);
        }
    }

    // =========================
    // 3. RHS для давления из дивергенции ПОТОКОВ
    // =========================

    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            double uR = u_fx(j, i+1);
            double uL = u_fx(j, i);
            double vT = v_fy(j+1, i);
            double vB = v_fy(j,   i);

            double div = (uR - uL) * inv_hx + (vT - vB) * inv_hy;
            rhs(j, i) = -rho0_ * div / std::max(dt, 1e-12);
        }
    }

    // =========================
    // 4. Решаем Пуассон
    // =========================

    for (std::size_t j = 0; j < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
            p_cc(j,i) = 0.0;

    conjugateGradient(A_, p_cons_, rhs_, nx_cells_, ny_cells_);

    // =========================
    // 5. Коррекция потоков на гранях через центровое давление
    // =========================

    // u на FaceX: u(i,j+1/2) -= dt/rho * dp/dx|face
    for (std::size_t j = 0; j < ny; ++j) {
        int jj = static_cast<int>(j);
        for (std::size_t i_face = 0; i_face < nx + 1; ++i_face) {
            int ifc = static_cast<int>(i_face);
            int iL  = wrap_i(ifc - 1);
            int iR  = wrap_i(ifc);

            double dpdx = (p_cc(jj, iR) - p_cc(jj, iL)) * inv_hx;
            u_fx(j, i_face) -= dt * inv_rho * dpdx;
        }
    }

    // v на FaceY: v(i+1/2,j) -= dt/rho * dp/dy|face
    for (std::size_t j_face = 0; j_face < ny + 1; ++j_face) {
        int jf = static_cast<int>(j_face);
        for (std::size_t i = 0; i < nx; ++i) {
            int ii = static_cast<int>(i);
            int jB = wrap_j(jf - 1);
            int jT = wrap_j(jf);

            double dpdy = (p_cc(jT, ii) - p_cc(jB, ii)) * inv_hy;
            v_fy(j_face, i) -= dt * inv_rho * dpdy;
        }
    }

    // На выходе 2-й фазы:
    //  - u_np1_, v_np1_ — центровые скорости на новом слое,
    //  - u_fx_, v_fx_, u_fy_, v_fy_ — потоковые скорости на новом слое (после давления),
    //  - p_cons_        — давление 2-й фазы.
}

// =======================
//   ТРЕТЬЯ ФАЗА CABARET
// =======================

void Cabaret::computeIIIPhase()
{
    const std::size_t nx = nx_cells_;
    const std::size_t ny = ny_cells_;

    // Скорости на новом временном слое (после 2-й фазы)
    auto &u_cc = u_np1_.data();
    auto &v_cc = v_np1_.data();

    auto &rhs  = rhs_.data();

    const double dt      = tau_;
    const double inv_2hx = 1.0 / (2.0 * hx_);
    const double inv_2hy = 1.0 / (2.0 * hy_);

    // =========================
    // 1. RHS для давления из div u^{n+1} (центровые скорости)
    //    алгоритмически как в фазе I, но используем u_np1_, v_np1_
    // =========================

    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {

            bool is_left   = (i == 0);
            bool is_right  = (i == nx - 1);
            bool is_bottom = (j == 0);
            bool is_top    = (j == ny - 1);

            if (is_left || is_right || is_bottom || is_top) {
                rhs(j, i) = 0.0;
                continue;
            }

            std::size_t iL = i - 1;
            std::size_t iR = i + 1;
            std::size_t jB = j - 1;
            std::size_t jT = j + 1;

            double du_dx = (u_cc(j, iR) - u_cc(j, iL)) * inv_2hx;
            double dv_dy = (v_cc(jT, i) - v_cc(jB, i)) * inv_2hy;

            rhs(j, i) = -rho0_ * (du_dx + dv_dy) / std::max(dt, 1e-12);
        }
    }

    // работаем с u^{n+1}, v^{n+1} в центрах.
    pressure_phase_on_centers(u_np1_, v_np1_);

    // На выходе 3-й фазы:
    //  u_np1_, v_np1_ — окончательно скорректированные скорости на слое n+1,
    //  p_cons_        — давление фазы III,
    //  p_fx_, p_fy_   — соответствующее потоковое давление.
}

// =======================
//   ВРЕМЕННОЙ ШАГ
// =======================

void Cabaret::computeTau()
{
    auto &u_n = u_n_.data();
    auto &v_n = v_n_.data();

    double umax = 0.0;
    double vmax = 0.0;

    for (std::size_t j = 0; j < ny_cells_; ++j) {
        for (std::size_t i = 0; i < nx_cells_; ++i) {
            umax = std::max(umax, std::abs(u_n(j,i)));
            vmax = std::max(vmax, std::abs(v_n(j,i)));
        }
    }

    double vmax_tot = std::max(umax, vmax);
    if (vmax_tot < 1e-12) {
        tau_ = 0.1 * std::min(hx_, hy_);
    } else {
        tau_ = CABARET_CFL * std::min(hx_, hy_) / vmax_tot;
    }
}

// =======================
//   ПЕРЕХОД НА СЛЕДУЮЩИЙ СЛОЙ
// =======================

void Cabaret::goToNextStep()
{
    const std::size_t nx = nx_cells_;
    const std::size_t ny = ny_cells_;

    // 1. Сдвигаем центровые скорости: u^{n+1} -> u^n, v^{n+1} -> v^n
    auto &u_n   = u_n_.data();
    auto &v_n   = v_n_.data();
    auto &u_p1  = u_np1_.data();
    auto &v_p1  = v_np1_.data();

    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            u_n(j, i) = u_p1(j, i);
            v_n(j, i) = v_p1(j, i);
        }
    }

    // 2. Сдвигаем потоковые скорости:
    //    текущие (слой n+1) становятся "prev" для следующего шага

    auto &u_fx_prev = u_fx_prev_.data();
    auto &v_fx_prev = v_fx_prev_.data();
    auto &u_fy_prev = u_fy_prev_.data();
    auto &v_fy_prev = v_fy_prev_.data();

    auto &u_fx = u_fx_.data();
    auto &v_fx = v_fx_.data();
    auto &u_fy = u_fy_.data();
    auto &v_fy = v_fy_.data();

    // FaceX: ny × (nx+1)
    for (std::size_t j = 0; j < ny; ++j) {
        for (std::size_t i = 0; i < nx + 1; ++i) {
            u_fx_prev(j, i) = u_fx(j, i);
            v_fx_prev(j, i) = v_fx(j, i);
        }
    }

    // FaceY: (ny+1) × nx
    for (std::size_t j = 0; j < ny + 1; ++j) {
        for (std::size_t i = 0; i < nx; ++i) {
            u_fy_prev(j, i) = u_fy(j, i);
            v_fy_prev(j, i) = v_fy(j, i);
        }
    }

    // 4. Обновляем время и шаг по времени
    double t_prev = grid_t_.empty() ? 0.0 : grid_t_.back();
    grid_t_.push_back(t_prev + tau_);

    computeTau();
}

// =======================
//   ГРАНИЧНАЯ ФУНКЦИЯ ДЛЯ ДАВЛЕНИЯ
// =======================

double Cabaret::border_func_p(const std::pair<double, double>& /*pos*/)
{
    // Пока p = 0 на границе; можно усложнить при необходимости.
    return 0.0;
}

// =======================
//   Гаусс–Зейдель (если вдруг понадобится)
// =======================

void Cabaret::gauss_seidel_pressure(std::size_t max_iter, double tol)
{
    if (max_iter == 0) max_iter = 10000;
    if (tol <= 0.0) tol = 1e-8;

    auto &Adata = A_.data();
    auto &p     = p_cons_.data();
    auto &rhs   = rhs_.data();

    for (std::size_t iter = 0; iter < max_iter; ++iter) {
        double residual2 = 0.0;

        for (std::size_t j = 0; j < ny_cells_; ++j) {
            for (std::size_t i = 0; i < nx_cells_; ++i) {
                const Stencil5& st = Adata(j,i);
                double rhs_ij = rhs(j,i);

                if (st.L == 0.0 && st.R == 0.0 &&
                    st.B == 0.0 && st.T == 0.0 &&
                    std::abs(st.C - 1.0) < 1e-14) {
                    p(j,i) = rhs_ij;
                    continue;
                }

                std::size_t iL = (i == 0)            ? 0            : i - 1;
                std::size_t iR = (i == nx_cells_-1)  ? nx_cells_-1  : i + 1;
                std::size_t jB = (j == 0)            ? 0            : j - 1;
                std::size_t jT = (j == ny_cells_-1)  ? ny_cells_-1  : j + 1;

                double sum_nb =
                    st.L * p(j,  iL) +
                    st.R * p(j,  iR) +
                    st.B * p(jB, i) +
                    st.T * p(jT, i);

                double new_p = (rhs_ij - sum_nb) / st.C;
                double diff  = new_p - p(j,i);

                residual2 += diff * diff;
                p(j,i) = new_p;
            }
        }

        double residual = std::sqrt(residual2 / static_cast<double>(nx_cells_ * ny_cells_));
        if (residual < tol) break;
    }
}