#include <stdexcept>
#include <utility>

#include "../../include/sos/algebra/monomial.hpp"

namespace sos::algebra {

    /*
     * The degree is summed over the member exps: the parameter e
     * is empty after the move.
     */
    monomialT::monomialT(exponents e): exps(std::move(e)), deg(0) {
       for (exponent x : exps) {
            deg += x;
       }
    }

    degree
    monomialT::get_degree() const {
        return(deg);
    }

    const exponents&
    monomialT::get_exponents() const {
        return(exps);
    }

    bool
    monomialT::operator< (const monomialT& other) const {
        return(exps < other.exps);
    }

    bool
    monomialT::operator==(const monomialT& other) const {
        return(exps == other.exps);
    }

    bool
    monomialT::operator!=(const monomialT& other) const {
        return(!(*this == other));
    }

    monomialT
    monomialT::operator* (const monomialT& other) const {
        if (exps.size() != other.exps.size()) {
            throw std::invalid_argument("product of monomials with different numbers of variables.");
        }

        exponents sum(exps.size());
        for (size_t v = 0; v < exps.size(); ++v) {
            sum[v] = exps[v] + other.exps[v];
        }
        return(monomialT(std::move(sum)));
    }

} // end namespace sos::algebra
