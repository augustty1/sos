#include <exception>
#include <iostream>

#include "../include/sos/algebra/mvpolynomial.hpp"
#include "../include/sos/gram/monomial_basis.hpp"
#include "../include/sos/gram/gram_index.hpp"
#include "../include/sos/gram/gram_system.hpp"
#include "../include/sos/sdp/sdp_problem.hpp"
#include "../include/sos/sdp/sdp_solution.hpp"
#include "../include/sos/sdp/scip_solver.hpp"

int main() {
    try {
        sos::algebra::mvPolynomialT poly;
        sos::gram::monomialBasisT basis(poly);

        poly.display();
        basis.display();

        sos::gram::gramIndexT gram_index(basis);
        sos::gram::gramSystemT system(gram_index, poly);
        sos::sdp::sdpProblemT sdp_problem(gram_index, system);
        sdp_problem.display();

        const sos::sdp::scipSolverT solver;
        const sos::sdp::sdpSolutionT sdp_solution = solver.solve(sdp_problem);
        sdp_solution.display();

        if (sdp_solution.get_status() != sos::sdp::sdpStatusT::feasible) {
            return(2);
        }
    }
    catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << '\n';
        return(1);
    }
    return(0);
}
