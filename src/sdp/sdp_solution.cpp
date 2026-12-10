#include <utility>
#include <vector>

#include "../../include/sos/sdp/sdp_solution.hpp"

namespace sos::sdp {

    /* vals is empty after the move */
    sdpSolutionT::sdpSolutionT(sdpStatusT st, std::vector<double> vals) : status(st), values(std::move(vals)) {
    }

    sdpStatusT
    sdpSolutionT::get_status() const {
        return(status);
    }

    size_t
    sdpSolutionT::get_num_vars() const {
        return(values.size());
    }

    double
    sdpSolutionT::get_value(size_t v) const {
        return(values[v]);
    }

} // end namespace sos::sdp
