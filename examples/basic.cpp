#include <BigNUMBER.hpp>
#include <iostream>

int main() {
    using namespace bignumber::literals;
    const bignumber::BigINT power = bigint::fastPow(2_bi, 100);
    const bignumber::BigFLOAT third = (1_bf).divide(3_bf, 12);
    const auto root = bigfloat::sqrt(2_bf, 12);
    std::cout << power << '\n' << third << '\n' << root << '\n';
    return power == 1267650600228229401496703205376_bi &&
           third == 0.333333333333_bf && root == 1.41421356237_bf ? 0 : 1;
}
