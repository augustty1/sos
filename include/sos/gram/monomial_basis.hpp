/**
 * @file monomial_basis.hpp
 * @brief Defines a monomial basis, a vector of monomials of
 *        degree at most half of the degree of the polynomial.
 *        The number of entries in the vector is C(n+d, d).
 *        Note that the monomial indices are all tuples of 
 *        length n with non-negative integer entries summing
 *        to at most d, which can be generated with recursion
 *        and backtracking.
 *        If the input polynomial is homogeneous of degree 2d,
 *        then it is sufficient to restrict the components of
 *        monomial basis to the monomials of degree exactly
 *        equal to d.
 *        Monomials are ordered by degree, and inside the same
 *        degree by the exponent of x_0 (then x_1, ...).
 * @author Augusto Guerra
 * @date 2026-11-03
 * @copyright Copyright (c) 2026 Augusto Guerra
 */

#ifndef MONOMIAL_BASIS_HPP
#define MONOMIAL_BASIS_HPP

#include <vector>

#include <cstddef>
#include<cstdint>

#include "../algebra/types.hpp"
#include "../algebra/monomial.hpp"
#include "../algebra/mvpolynomial.hpp"

namespace sos::gram {

    class monomialBasisT {
            std::vector<algebra::monomialT> monomials;
            algebra::degree maxdeg;     /* half of the polynomial's degree */
            uint64_t nvars;
            bool homogeneous;

            void addDegree(algebra::degree d);
            void generate(uint64_t v, algebra::degree remain, algebra::exponents& curr);

        public:
            monomialBasisT(const algebra::mvPolynomialT& poly);

            algebra::degree get_degree() const;
            uint64_t get_nvars() const;
            size_t get_size() const;
            const std::vector<algebra::monomialT>& get_monomials() const;
            bool is_homogeneous() const;

            const algebra::monomialT& operator[](size_t i) const;

            void display() const;
    };

}

#endif // MONOMIAL_BASIS_HPP
