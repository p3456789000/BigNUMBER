#ifndef BIGNUMBER_HPP_INCLUDED
#define BIGNUMBER_HPP_INCLUDED

#include "BigINT/bigintmath.hpp"
#include "BigFLOAT/bigfloatmath.hpp"

namespace bignumber {
using bigint::BigINT;
using bigfloat::BigFLOAT;

namespace literals {
using bigint::literals::operator""_bi;
using bigfloat::literals::operator""_bf;
} // namespace literals
} // namespace bignumber

#endif
