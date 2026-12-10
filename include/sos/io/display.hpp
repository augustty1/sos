/**
 * @file monomial.hpp
 * @brief Defines the differnt views of code classes.
 * @author Augusto Guerra
 * @date 2026-11-02
 * @copyright Copyright (c) 2026 Augusto Guerra
 */

#ifndef DISPLAY_HPP
#define DISPLAY_HPP

#include <iostream>

#include "../algebra/monomial.hpp"
#include "../algebra/mvpolynomial.hpp"
#include "../gram/monomial_basis.hpp"
#include "../sdp/sdp_problem.hpp"
#include "../sdp/sdp_solution.hpp"

namespace sos::algebra {

    std::ostream& operator<<(std::ostream& os, const monomialT& mon);

    std::ostream& operator<<(std::ostream& os, const mvPolynomialT& poly);

} // end namespace sos::algebra

namespace sos::gram {

    std::ostream& operator<<(std::ostream& os, const monomialBasisT& basis);

} // end namespace sos::gram

namespace sos::sdp {

    std::ostream& operator<<(std::ostream& os, sdpStatusT st);

} // end namespace sos::sdp

#endif // DISPLAY_HPP
