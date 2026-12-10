/*
 * @file sdp_solution.hpp
 * @brief What an SDP solver returns for an sdpProblemT. A status
 *        and, when a point was found, the floating-point value of
 *        every variable.
 *
 *        values[v] is y_v, in the numbering of sdpProblemT: with a
 *        single block, y_v = q_k with k = v.
 *        If the status is not feasible there are no values
 *        (get_num_vars() == 0).
 */

#ifndef SDP_SOLUTION_HPP
#define SDP_SOLUTION_HPP

#include <vector>

#include <cstddef>

namespace sos::sdp {

    enum class sdpStatusT {
        feasible,
        infeasible,
        unknown
    };

    class sdpSolutionT {
            sdpStatusT status;
            std::vector<double> values;     /* v -> y_v, empty unless status is feasible */

        public:
            /* takes the values by value, copies an lvalue, moves a temporary */
            sdpSolutionT(sdpStatusT st, std::vector<double> vals);

            sdpStatusT get_status() const;
            size_t get_num_vars() const;    /* V, or 0 if there are no values */
            double get_value(size_t v) const;

            void display() const;
    };

} // end namespace sos::sdp

#endif // SDP_SOLUTION_HPP
