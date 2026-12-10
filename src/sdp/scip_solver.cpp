#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <scip/scip.h>
#include <scip/cons_sdp.h>
#include <scip/scipsdpdefplugins.h>
#include <scippp/model.hpp>

#include "../../include/sos/sdp/scip_solver.hpp"

namespace sos::sdp {

    namespace {

        /*
         * Every call to SCIP's C API returns a SCIP_Retcode. 
         * SCIP_OKAY means success.
         */
        void
        check(SCIP_Retcode r) {
            if (r != SCIP_OKAY) {
                throw std::runtime_error("SCIP error, code " + std::to_string(static_cast<int>(r)));
            }
        }

        /*
         * Owns one SCIP environment with the SCIP-SDP plugins.
         */
        class scipEnvT {
                SCIP* scip;

            public:
                scipEnvT();
                ~scipEnvT();

                scipEnvT(const scipEnvT&) = delete;
                scipEnvT& operator=(const scipEnvT&) = delete;

                SCIP* get() const;
        };

        scipEnvT::scipEnvT() : scip(nullptr) {
            check(SCIPcreate(&scip));

            const SCIP_Retcode r = SCIPSDPincludeDefaultPlugins(scip);
            if (r != SCIP_OKAY) {
                SCIPfree(&scip);
                check(r);
            }
        }

        scipEnvT::~scipEnvT() {
            SCIPfree(&scip);
        }

        SCIP*
        scipEnvT::get() const {
            return(scip);
        }

    } // end namespace

    scipSolverT::scipSolverT(std::optional<double> tol, bool verb) : feastol(tol), verbose(verb) {
    }

    sdpSolutionT
    scipSolverT::solve(const sdpProblemT& prob) const {
        scipEnvT env;
        SCIP* scip = env.get();

        if (feastol.has_value()) {
            check(SCIPsetRealParam(scip, "numerics/feastol", feastol.value()));
            check(SCIPsetRealParam(scip, "relaxing/SDP/sdpsolverfeastol", feastol.value()));
        }
        if (!verbose) {
            check(SCIPsetIntParam(scip, "display/verblevel", 0));
        }

        scippp::Model model("gram", scip, false);
        model.setScipCallWrapper(check);

        const size_t V = prob.get_num_vars();
        std::vector<scippp::Var> y;
        y.reserve(V);
        for (size_t v = 0; v < V; ++v) {
            y.push_back(model.addVar("y" + std::to_string(v),
                                     0.0,
                                     scippp::VarType::CONTINUOUS,
                                     std::nullopt,
                                     std::nullopt));
        }

        for (size_t e = 0; e < prob.get_num_eqs(); ++e) {
            scippp::LinExpr expr;
            for (size_t pos = prob.eq_begin(e); pos < prob.eq_end(e); ++pos) {
                expr += prob.get_eq_coef(pos).get_d() * y[prob.get_eq_var(pos)];
            }
            model.addConstr(expr == prob.get_eq_rhs(e).get_d(), "eq" + std::to_string(e));
        }

        for (size_t b = 0; b < prob.get_num_blocks(); ++b) {
            const size_t first = prob.block_begin(b);
            const size_t nv = prob.block_end(b) - first;

            std::vector<int> rows(nv);
            std::vector<int> cols(nv);
            std::vector<int> nnz(nv, 1);
            std::vector<double> vals(nv, 1.0);
            std::vector<int*> rowp(nv);
            std::vector<int*> colp(nv);
            std::vector<double*> valp(nv);
            std::vector<SCIP_VAR*> vars(nv);

            for (size_t t = 0; t < nv; ++t) {
                rows[t] = static_cast<int>(prob.get_col(first + t));
                cols[t] = static_cast<int>(prob.get_row(first + t));
                rowp[t] = &rows[t];
                colp[t] = &cols[t];
                valp[t] = &vals[t];
                vars[t] = y[first + t].getVar();
            }

            const std::string name = "psd" + std::to_string(b);
            SCIP_CONS* cons = nullptr;
            check(SCIPcreateConsSdp(scip, &cons, name.c_str(),
                                    static_cast<int>(nv),
                                    static_cast<int>(nv),
                                    static_cast<int>(prob.get_block_size(b)),
                                    nnz.data(),
                                    colp.data(),
                                    rowp.data(),
                                    valp.data(),
                                    vars.data(),
                                    0, nullptr, nullptr, nullptr,
                                    FALSE));
            check(SCIPaddCons(scip, cons));
            check(SCIPreleaseCons(scip, &cons));
        }

        model.solve();

        const SCIP_Status status = model.getStatus();
        if (status == SCIP_STATUS_INFEASIBLE) {
            return(sdpSolutionT(sdpStatusT::infeasible, {}));
        }
        if (status != SCIP_STATUS_OPTIMAL || model.getNSols() == 0) {
            return(sdpSolutionT(sdpStatusT::unknown, {}));
        }

        const scippp::Solution sol = model.getBestSol();
        std::vector<double> values(V);
        for (size_t v = 0; v < V; ++v) {
            values[v] = y[v].getSolVal(sol);
        }
        return(sdpSolutionT(sdpStatusT::feasible, std::move(values)));
    }

} // end namespace sos::sdp
