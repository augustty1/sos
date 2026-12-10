#include <cstdint>
#include <stdexcept>

#include "../../include/sos/gram/monomial_basis.hpp"

namespace sos::gram {

    monomialBasisT::monomialBasisT(const algebra::mvPolynomialT& poly) : maxdeg(0), nvars(poly.get_nvars()), homogeneous(poly.is_homogeneous()) {
        if (poly.get_degree() % 2 !=0 ) {
            throw std::runtime_error("polynomial of odd degree is not a sum of squares.");
        }
        maxdeg = poly.get_degree() / 2;

        if (homogeneous) {
            addDegree(maxdeg);
        }
        else {
            for (algebra::degree d = 0; d <= maxdeg; ++d) {
                addDegree(d);
            }
        }
    }

    /*
     * x_v takes each exponents e  from 0 to remain, and the variables after
     * it shares the rest. The last varible takes whatever is left, so every
     * call reaches a monomial and each one is generated once.
     */
    void
    monomialBasisT::generate(uint64_t v, algebra::degree remain, algebra::exponents& curr) {
        if (v+1 == nvars) {
            curr[v] = remain;
            monomials.push_back(algebra::monomialT(curr));
            return;
        }
        
        for (algebra::degree e = 0; e <= remain; ++e) {
            curr[v] = e;
            generate(v+1, remain-e, curr);
        }
    }

    void
    monomialBasisT::addDegree(algebra::degree d) {
        algebra::exponents curr(nvars);
        if (nvars == 0){
            if (d == 0) {
                monomials.push_back(algebra::monomialT(curr));
            }
            return;
        }
        generate(0,d,curr);
    }

    algebra::degree
    monomialBasisT::get_degree() const {
        return(maxdeg);
    }

    uint64_t
    monomialBasisT::get_nvars() const {
        return(nvars);
    }

    size_t
    monomialBasisT::get_size() const {
        return(monomials.size());
    }

    const std::vector<algebra::monomialT>&
    monomialBasisT::get_monomials() const {
        return(monomials);
    }

    bool
    monomialBasisT::is_homogeneous() const {
        return(homogeneous);
    }

    const algebra::monomialT& 
    monomialBasisT::operator[](size_t i) const {
        return(monomials[i]);    
    }

} // end namespace sos::gram

