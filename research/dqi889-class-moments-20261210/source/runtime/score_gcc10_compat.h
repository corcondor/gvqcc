// GCC 10's Windows standard library predates std::bit_cast.
// All KickMix uses in this build are runtime bit-pattern copies.
#pragma once
#include <bit>
#include <cstring>
#include <type_traits>

#ifndef __cpp_lib_bit_cast
namespace std {
template <class To, class From>
To bit_cast(const From &value) noexcept {
    static_assert(sizeof(To) == sizeof(From));
    static_assert(is_trivially_copyable_v<To> && is_trivially_copyable_v<From>);
    To result{};
    memcpy(&result, &value, sizeof(result));
    return result;
}
}
#endif
