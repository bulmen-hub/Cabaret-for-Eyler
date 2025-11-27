#ifndef FIELD2D_H
#define FIELD2D_H

#include <vector>
#include <cstddef>
#include <stdexcept>
#include <algorithm>

// Универсальное 2D-поле T(j, i)
// j — индекс по y (строка), i — индекс по x (столбец)
template <typename T>
class Field2D
{
public:
    using value_type      = T;
    using container_type  = std::vector<value_type>;
    using size_type       = std::size_t;
    using reference       = value_type&;
    using const_reference = const value_type&;

private:
    size_type nx_ = 0;   // число ячеек по x
    size_type ny_ = 0;   // число ячеек по y
    container_type data_;

public:
    Field2D() = default;

    Field2D(size_type ny, size_type nx, const value_type& init = value_type{})
        : nx_(nx), ny_(ny), data_(nx * ny, init)
    {}

    // изменение размера с переинициализацией
    void resize(size_type ny, size_type nx, const value_type& init = value_type{})
    {
        nx_ = nx;
        ny_ = ny;
        data_.assign(nx_ * ny_, init);
    }

    // изменение размера с сохранением cтарых данных
    void resize_preserve(size_type ny, size_type nx, const value_type& init = value_type{})
    {
        container_type new_data(nx * ny, init);

        size_type min_nx = std::min(nx_, nx);
        size_type min_ny = std::min(ny_, ny);

        for (size_type j = 0; j < min_ny; ++j)
        {
            for (size_type i = 0; i < min_nx; ++i)
            {
                new_data[j * nx + i] = (*this)(j, i);
            }
        }

        nx_ = nx;
        ny_ = ny;
        data_.swap(new_data);
    }

    size_type nx() const noexcept { return nx_; }
    size_type ny() const noexcept { return ny_; }

    bool empty() const noexcept { return data_.empty(); }

    // доступ с проверкой границ (опционально можно использовать в debug)
    reference at(size_type j, size_type i)
    {
        if (j >= ny_ || i >= nx_)
            throw std::out_of_range("Field2D::at: index out of range");
        return data_[j * nx_ + i];
    }

    const_reference at(size_type j, size_type i) const
    {
        if (j >= ny_ || i >= nx_)
            throw std::out_of_range("Field2D::at: index out of range");
        return data_[j * nx_ + i];
    }

    // быстрый доступ без проверки
    reference operator()(size_type j, size_type i) noexcept
    {
        return data_[j * nx_ + i];
    }

    const_reference operator()(size_type j, size_type i) const noexcept
    {
        return data_[j * nx_ + i];
    }

    // прямой доступ к хранимым данным (для вывода / библиотек и т.п.)
    value_type*       data()       noexcept { return data_.data(); }
    const value_type* data() const noexcept { return data_.data(); }

    size_type raw_size() const noexcept { return data_.size(); }

    // простые итераторы (если когда-нибудь захочется range-based for)
    auto begin()        noexcept { return data_.begin();  }
    auto end()          noexcept { return data_.end();    }
    auto begin()  const noexcept { return data_.begin();  }
    auto end()    const noexcept { return data_.end();    }
    auto cbegin() const noexcept { return data_.cbegin(); }
    auto cend()   const noexcept { return data_.cend();   }
};

#endif // FIELD2D_H