/*
 * @file scip_solver.hpp
 * @brief The only entry point to SCIP-SDP, solves an sdpProblemT
 *        and returns an sdpSolutionT.
 *        The SCIP instance is created and freed inside solve().
 *
 *        feastol, when given, is applied to numerics/feastol and to
 *        relaxing/SDP/sdpsolverfeastol (accepted range [1e-17, 1e-3]).
 *        When empty, neither parameter is touched and SCIP-SDP keeps
 *        its defaults 1e-5.
 */

#ifndef SCIP_SOLVER_HPP
#define SCIP_SOLVER_HPP

#include <optional>

#include "sdp_problem.hpp"
#include "sdp_solution.hpp"

namespace sos::sdp {

    class scipSolverT {
            std::optional<double> feastol;  /* when empty, keep SCIP-SDP's defaults */
            bool verbose;                   /* print the SCIP log */

        public:
            explicit scipSolverT(std::optional<double> tol = std::nullopt, bool verb = false);
            sdpSolutionT solve(const sdpProblemT& prob) const;
    };

} // end namespace sos::sdp

#endif // SCIP_SOLVER_HPP
