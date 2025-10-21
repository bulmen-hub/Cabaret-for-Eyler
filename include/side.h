#ifndef SIDE_H
#define SIDE_H

#include "cell.h"
#include <vector>

/*
    Класс представляет из себя срез слоя по x (y в пределах от j до j+1)
*/
template <typename A>
class Side
{
private:
    std::vector<Cell<A>> side;
    
public:
    Side();
    Side(size_t cnt_x);

    Cell<A>& operator[](size_t i_x);
    const Cell<A>& operator[](size_t i_x) const;
};

// Реализация методов Side

template <typename A>
Side<A>::Side() : side(0) {}

template <typename A>
Side<A>::Side(size_t cnt_x) : side(cnt_x) {}

template <typename A>
Cell<A>& Side<A>::operator[](size_t i_x) {
    return side[i_x];
}

template <typename A>
const Cell<A>& Side<A>::operator[](size_t i_x) const {
    return side[i_x];
}

#endif