#include <vector>

#include "../../include/sos/gram/gram_system.hpp"

namespace sos::gram {    

    gramSystemT::gramSystemT(const gramIndexT& gi, const algebra::mvPolynomialT& poly) {
        const size_t M = gi.get_num_products();
        const algebra::monomialToCoeff& terms = poly.get_terms();

        rhs.assign(M, algebra::coefficient(0));

        size_t g = 0;
        for (const auto& [mon, coef] : terms) {
            while (g < M && gi.get_monomial(g) != mon) {
                ++g;
            }
            if (g == M) {
                break;
            }
            rhs[g] = coef;
            ++g;
        }
    }

    size_t
    gramSystemT::get_num_rows() const {
        return(rhs.size());
    }

    const algebra::coefficient
    gramSystemT::get_rhs(size_t g) const {
        return(rhs[g]);
    }

} // end namespace sos::gram
