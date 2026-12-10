/*
 * @file gram_index.hpp
 * @brief Relation between the entries of the Gram
 * matrix Q and the monomials of m^T Q m, where m
 * is the monomial basis.
 *
 * Entries of Q are numbered by k over the upper triangle
 * (i<=j), row by row
 *      k(i,j) = i*N - i(i+1)/2 + j,
 *  with K = N(N+1)/2 of them.
 *  Distinct products m_i*m_j are numbered by g, with M of them,
 *  in the order of monomialT::operator< (lexicographic on the
 *  exponent vectors). It is the same order as the std::map of
 *  mvPolynomialT::terms, so products and the terms of p can be
 *  walked together in one pass. It is not the order of the basis
 *  (by degree, then by the exponent of x_0).
 *  Every k belongs to exactly one g: the groups are a partition
 *  of {0, ..., K-1}.
 *
 *  Matching the coefficient of the monomial of g in
 *  m^T Q m = p gives one linear equation per group
 *      sum_{k in g} mult(k) * q_k = p_g,
 *  with mult(k) = 1 on the diagonal and 2 off it (Q_ij = Q_ji).
 *
 *  The sum of mult(k) over a group is n(gamma) of Peyrl-Parrilo,
 *  Prop. 7: the number of ordered pairs (i,j) with m_i*m_j = gamma.
 *  It is stored per group in cardinality. The projection onto
 *  the affine subspace shifts every q_k of group g by
 *  (p_g - sum_{k in g} mult(k) * q_k) / cardinality(g).
*/

#ifndef GRAM_INDEX_HPP
#define GRAM_INDEX_HPP

#include <vector>

#include <cstddef>

#include "../algebra/monomial.hpp"
#include "monomial_basis.hpp"

namespace sos::gram {

    class gramIndexT {
            size_t basis_size;                          /* N */
            std::vector<algebra::monomialT> products;   /* g -> m_i*m_j, sorted by monomialT::operator<, no repetition */
            std::vector<size_t> groupEntries;           /* k's grouped by g, ascending in a group */
            std::vector<size_t> groupStart;             /* g -> start of its group in groupEntries, M+1 of them */
            std::vector<size_t> productOf;              /* k -> g */
            std::vector<size_t> multOf;                 /* k -> 1 if i == j, 2 otherwise */
            std::vector<size_t> cardinality;            /* g -> n(gamma) = sum of mult(k) over the group */

            std::vector<algebra::monomialT> computeEntryProducts(const monomialBasisT& mb) const;
            void computeProducts(const std::vector<algebra::monomialT>& entryProducts);
            void computeProductOf(const std::vector<algebra::monomialT>& entryProducts);
            void computeGroups();
            void computeMults();
            void computeCardinality();

        public:
            explicit gramIndexT(const monomialBasisT& mb);

            size_t get_basis_size() const;      /* N */
            size_t get_num_entries() const;     /* K */
            size_t get_num_products() const;    /* M */

            /* i, j < N, in any order */
            size_t entry(size_t i, size_t j) const;

            size_t get_group(size_t k) const;
            size_t get_group(size_t i, size_t j) const;

            size_t get_mult(size_t k) const;

            size_t get_cardinality(size_t g) const;

            const algebra::monomialT& get_monomial(size_t g) const;

            size_t group_begin(size_t g) const;
            size_t group_end(size_t g) const;
            size_t get_entry(size_t pos) const;
    };

} // end namespace sos::gram

#endif // GRAM_INDEX_HPP
