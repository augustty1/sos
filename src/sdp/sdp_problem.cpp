#include <vector>

#include "../../include/sos/sdp/sdp_problem.hpp"

namespace sos::sdp {

    sdpProblemT::sdpProblemT(const gram::gramIndexT& gi, const gram::gramSystemT& sys) {
        computeBlocks(gi);
        computePositions(gi);
        computeEquations(gi);
        computeRhs(sys);
    }

    /*
     * A single PSD block for now.
     */
    void
    sdpProblemT::computeBlocks(const gram::gramIndexT& gi) {
        blockSize.assign(1, gi.get_basis_size());
        blockStart.assign(2,0);
        blockStart[1] = gi.get_num_entries(); /* we need the block end by now */
    }

    /*
     * y_v is the entry (i,j), i <= j, of its block.
     * With a single block v = k, so the loop follows the
     * numbering of entry (i,j).
     */
    void
    sdpProblemT::computePositions(const gram::gramIndexT& gi) {
        const size_t N = gi.get_basis_size();
        const size_t K = gi.get_num_entries();

        rowOf.assign(K,0);
        colOf.assign(K,0);
        
        for (size_t i = 0; i < N; ++i) {
            for (size_t j = i; j < N; ++j) {
                const size_t k = gi.entry(i,j);
                rowOf[k] = i;
                colOf[k] = j;
            }
        }
    }

    /*
     * Equation e is group g of the gram index. its terms are the
     * k's of the group, with coefficient mult(k). The positions are
     * the same as in the groups of the index.
     */
    void
    sdpProblemT::computeEquations(const gram::gramIndexT& gi) {
        const size_t M = gi.get_num_products();
        const size_t K = gi.get_num_entries();

        eqStart.assign(M+1,0);
        eqVars.assign(K,0);
        eqCoefs.assign(K, algebra::coefficient(0));

        for (size_t g = 0; g < M; ++g) {
            eqStart[g+1] = gi.group_end(g);
            for (size_t pos = gi.group_begin(g); pos < gi.group_end(g); ++pos) {
                const size_t k = gi.get_entry(pos);
                eqVars[pos] = k;
                eqCoefs[pos] = gi.get_mult(k);
            }
        }
    }

    /* sys must be built from the same gram index*/
    void
    sdpProblemT::computeRhs(const gram::gramSystemT& sys) {
        const size_t E = sys.get_num_rows();

        eqRhs.assign(E, algebra::coefficient(0));
        for (size_t e = 0; e < E; ++e) {
            eqRhs[e] = sys.get_rhs(e);
        }
    }

    size_t
    sdpProblemT::get_num_vars() const {
        return(blockStart.back());
    }

    size_t
    sdpProblemT::get_num_blocks() const {
        return(blockSize.size());
    }

    size_t
    sdpProblemT::get_block_size(size_t b) const {
        return(blockSize[b]);
    }

    size_t
    sdpProblemT::block_begin(size_t b) const {
        return(blockStart[b]);
    }

    size_t
    sdpProblemT::block_end(size_t b) const {
        return(blockStart[b + 1]);
    }

    size_t
    sdpProblemT::get_row(size_t v) const {
        return(rowOf[v]);
    }

    size_t
    sdpProblemT::get_col(size_t v) const {
        return(colOf[v]);
    }

    size_t
    sdpProblemT::get_num_eqs() const {
        return(eqRhs.size());
    }

    size_t
    sdpProblemT::eq_begin(size_t e) const {
        return(eqStart[e]);
    }

    size_t
    sdpProblemT::eq_end(size_t e) const {
        return(eqStart[e + 1]);
    }

    size_t
    sdpProblemT::get_eq_var(size_t pos) const {
        return(eqVars[pos]);
    }

    const algebra::coefficient&
    sdpProblemT::get_eq_coef(size_t pos) const {
        return(eqCoefs[pos]);
    }

    const algebra::coefficient&
    sdpProblemT::get_eq_rhs(size_t e) const {
        return(eqRhs[e]);
    }

} // end namespace sos::sdp
