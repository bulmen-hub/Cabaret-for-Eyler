#ifndef CELL_H
#define CELL_H

#include <utility>
#include <type_traits>

/*
    Класс представляет из себя ячейку с 5-ю точками
    ---T---
    |     |
    L  C  R
    |     |
    ---B---
    Класс будет использован для функций U, V и P

    Для грани по y:
    B - L
    T - R

    Также возможна следующая конфигурация для потоковых слоев
    L_y-R_y
    |     |
    |  C  |
    |     |
    L_x-R_x
*/
template <typename A>
class Cell
{
private:               
    A L;               
    A R;
    A B;               
    A T;               
    A center;          

public:
    // Конструктор по умолчанию (инициализация нулями)
    Cell() {
        if constexpr (std::is_same_v<A, std::pair<double, double>>) {
            L = R = B = T = center = {0.0, 0.0};
        } else {
            L = R = B = T = center = A(0.0);
        }
    }

    // Основной конструктор (принимает 5 значений типа A)
    Cell(A left, A bottom, A right, A top, A center) 
        : L(left), R(right), B(bottom), T(top), center(center) {}

    // Конструктор для double → pair<A, A> (если A = pair<double, double>)
    template <typename Ty = A, typename = std::enable_if_t<std::is_same_v<Ty, std::pair<double, double>>>>
    Cell(double value) {
        L = {value, value};
        R = {value, value};
        B = {value, value};
        T = {value, value};
        center = {value, value};
    }

    A& L_x() { return L; }      
    A& R_x() { return R; }      
    A& L_y() { return B; }      
    A& R_y() { return T; }      
    A& C()   { return center; } 
    
    const A& L_x() const { return L; }      
    const A& R_x() const { return R; }      
    const A& L_y() const { return B; }      
    const A& R_y() const { return T; }      
    const A& C()   const { return center; }
};

#endif