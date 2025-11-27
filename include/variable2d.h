#ifndef VARIABLE2D_H
#define VARIABLE2D_H

#include <string>
#include "field2d.h"

// Где живёт переменная на сетке
enum class Location2D
{
    CellCenter, // (i+1/2, j+1/2) — центры ячеек
    Node,       // (i, j)         — узлы
    FaceX,      // (i+1/2, j)     — середины граней, перпендикулярных X
    FaceY       // (i, j+1/2)     — середины граней, перпендикулярных Y
};

// Универсальная "переменная на сетке" 2D
// Оборачивает Field2D<T> и хранит имя + расположение
template <typename T>
class Variable2D
{
public:
    using value_type = T;

private:
    std::string name_;  // название переменной (например, "u_n", "p_c")
    Location2D  loc_;   // где она живёт
    Field2D<value_type> field_;

public:
    Variable2D() = default;

    Variable2D(const std::string& name,
               Location2D loc,
               std::size_t ny,
               std::size_t nx,
               const value_type& init = value_type{})
        : name_(name),
          loc_(loc),
          field_(ny, nx, init)
    {}

    // доступ к метаданным
    const std::string& name() const noexcept { return name_; }
    Location2D location() const noexcept { return loc_; }

    void set_name(const std::string& name) { name_ = name; }
    void set_location(Location2D loc) noexcept { loc_ = loc; }

    // размеры
    std::size_t nx() const noexcept { return field_.nx(); }
    std::size_t ny() const noexcept { return field_.ny(); }

    // изменение размера
    void resize(std::size_t ny, std::size_t nx, const value_type& init = value_type{})
    {
        field_.resize(ny, nx, init);
    }

    void resize_preserve(std::size_t ny, std::size_t nx, const value_type& init = value_type{})
    {
        field_.resize_preserve(ny, nx, init);
    }

    // доступ к данным
    Field2D<value_type>& data() noexcept { return field_; }
    const Field2D<value_type>& data() const noexcept { return field_; }

    value_type& operator()(std::size_t j, std::size_t i) noexcept
    {
        return field_(j, i);
    }

    const value_type& operator()(std::size_t j, std::size_t i) const noexcept
    {
        return field_(j, i);
    }

    // доступ с проверкой границ (если захочешь использовать)
    value_type& at(std::size_t j, std::size_t i)
    {
        return field_.at(j, i);
    }

    const value_type& at(std::size_t j, std::size_t i) const
    {
        return field_.at(j, i);
    }

    bool empty() const noexcept { return field_.empty(); }

    // итераторы, если вдруг пригодятся
    auto begin() noexcept { return field_.begin(); }
    auto end()   noexcept { return field_.end();   }
    auto begin() const noexcept { return field_.begin(); }
    auto end()   const noexcept { return field_.end();   }
    auto cbegin() const noexcept { return field_.cbegin(); }
    auto cend()   const noexcept { return field_.cend();   }
};

#endif // VARIABLE2D_H