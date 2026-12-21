#pragma once

#include <charconv>
#include <cstddef>
#include <iostream>
#include <string_view>

namespace test_cli {

inline bool parse_log(std::string_view arg, size_t min, size_t max, size_t &value)
{
    const auto end = arg.data() + arg.size();
    const auto result = std::from_chars(arg.data(), end, value);
    return result.ec == std::errc{} && result.ptr == end && value >= min && value <= max;
}

inline int usage(int argc, const char *syntax)
{
    (argc == 1 ? std::cout : std::cerr) << "Usage: " << syntax << '\n';
    return argc == 1 ? 0 : 2;
}

} // namespace test_cli
