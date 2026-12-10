/*
 * @file gram_system.hpp
 * @brief Right-hand side of the linear system that
 *        matches m^T Q m with the input polynomial p.
 *
 *        For each group g of the gram index
 *          sum_{k in g} mult(k)*q_k = rhs(g)
 */

#ifndef GRAM_SYSTEM_HPP
#define GRAM_SYSTEM_HPP

#include <vector>

#include <cstddef>

#include "../algebra/types.hpp"
#include "../algebra/mvpolynomial.hpp"
#include "gram_index.hpp"

namespace sos::gram {
 
    class gramSystemT {

            std::vector<algebra::coefficient> rhs; 
        public:
            gramSystemT(const gramIndexT& gi, const algebra::mvPolynomialT& poly);
 
            size_t get_num_rows() const;    /* M */
            const algebra::coefficient get_rhs(size_t g) const;

    };

} // end namespace sos::gram

#endif // GRAM_SYSTEM_HPP
