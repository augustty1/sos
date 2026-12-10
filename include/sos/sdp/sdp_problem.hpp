/*
 * @file sdp_problem.hpp
 * @brief Feasibility SDP. Variables y_v, each variable is 
 *        one entry (i,j), i<=j of one PSD block b.
 *        The variables of block b are the contiguous range
 *        [block_begin(b), block_end(b)), in the order k of the block's
 *        gram index. y_v = q_k with k = v - block_begin(b).
 *
 *        Linear equations, e = 0..E-1, stored by rows
 *          sum_{pos in [eq_begin(e), eq_end(e))} coef(pos) * y_{var(pos)} = rhs(e)
 */

#ifndef SDP_PROBLEM_HPP
#define SDP_PROBLEM_HPP

#include <vector>

#include <cstddef>

#include "../algebra/types.hpp"
#include "../gram/gram_index.hpp"
#include "../gram/gram_system.hpp"

namespace sos::sdp {

    class sdpProblemT {
            std::vector<size_t> blockSize;  /* b-> N_b */
            std::vector<size_t> blockStart; /* b-> first variable of block b, B+1 of them */

            std::vector<size_t> rowOf; /* v-> i of its entry (i <= j) */
            std::vector<size_t> colOf; /* v-> j of its entry*/

            std::vector<size_t> eqStart;    /* e-> start of its terms, E+1 of them */
            std::vector<size_t> eqVars; /* pos-> variable of the term */
            std::vector<algebra::coefficient> eqCoefs; /* pos-> coefficient of the term */
            std::vector<algebra::coefficient> eqRhs; /* e -> right-hand side*/

            void computeBlocks(const gram::gramIndexT& gi);
            void computePositions(const gram::gramIndexT& gi);
            void computeEquations(const gram::gramIndexT& gi);
            void computeRhs(const gram::gramSystemT& sys);

        public:

            sdpProblemT(const gram::gramIndexT& gi, const gram::gramSystemT& sys);

            size_t get_num_vars() const;

            /* getters for blocks */
            size_t get_num_blocks() const;
            size_t get_block_size(size_t b) const;
            size_t block_begin(size_t b) const;
            size_t block_end(size_t b) const;
            size_t get_row(size_t v) const;
            size_t get_col(size_t v) const;

            /* getters for equations */
            size_t get_num_eqs() const;
            size_t eq_begin(size_t e) const;
            size_t eq_end(size_t e) const;
            size_t get_eq_var(size_t pos) const;
            const algebra::coefficient& get_eq_coef(size_t pos) const;
            const algebra::coefficient& get_eq_rhs(size_t e) const;

            void display() const;
    };

} // end namespace sos::sdp 

#endif // SDP_PROBLEM_HPP
