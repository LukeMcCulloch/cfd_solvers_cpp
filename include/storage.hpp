//=================================
// storage.hpp
//
// Storage<T>: owns one contiguous block of T.
//
// This is the only class in the array layer that manages memory, so it is
// the only one that needs the "rule of five" (destructor, copy constructor,
// copy assignment, move constructor, move assignment).  Classes built on top
// of it (Array2D) follow the "rule of zero": the compiler-generated versions
// are correct because they just copy/move a Storage.
//
// Keeping allocation in one place also means a device (CUDA) version can
// later replace this class without touching the math on top of it.
//=================================
#ifndef STORAGE_HPP
#define STORAGE_HPP

#include <algorithm>   // std::copy
#include <cstddef>     // std::size_t
#include <memory>      // std::unique_ptr
#include <utility>     // std::swap

template <class T>
class Storage {
public:
    Storage() = default;                       // empty: no allocation

    explicit Storage(std::size_t n)
        : size_(n), data_(n ? new T[n]() : nullptr) {}   // () zero-initializes

    ~Storage() = default;                      // unique_ptr frees the memory

    // Deep copy.
    Storage(const Storage& other)
        : size_(other.size_), data_(other.size_ ? new T[other.size_] : nullptr) {
        std::copy(other.data_.get(), other.data_.get() + size_, data_.get());
    }

    // Copy-and-swap: 'other' is already a copy (made by the by-value
    // parameter), so swapping is all that is left.  Self-assignment safe,
    // and if the copy throws, *this is unchanged.
    Storage& operator=(Storage other) noexcept {
        swap(other);
        return *this;
    }

    // Moves just hand over the pointer: no allocation, no element copies.
    Storage(Storage&& other) noexcept
        : size_(other.size_), data_(std::move(other.data_)) {
        other.size_ = 0;
    }

    void swap(Storage& other) noexcept {
        std::swap(size_, other.size_);
        std::swap(data_, other.data_);
    }

    std::size_t size() const noexcept { return size_; }
    T*       data()       noexcept { return data_.get(); }
    const T* data() const noexcept { return data_.get(); }

    T&       operator[](std::size_t i)       { return data_[i]; }
    const T& operator[](std::size_t i) const { return data_[i]; }

private:
    std::size_t          size_ = 0;
    std::unique_ptr<T[]> data_;
};

#endif // STORAGE_HPP