#include <algorithm>
#include <utility>
#include <vector>

#include "../../include/sos/gram/gram_index.hpp"

namespace sos::gram {

    gramIndexT::gramIndexT(const monomialBasisT& mb) : basis_size(mb.get_size()) {
        const std::vector<algebra::monomialT> entryProducts = computeEntryProducts(mb);

        computeProducts(entryProducts);
        computeProductOf(entryProducts);
        computeGroups();
        computeMults();
        computeCardinality();
    }

    /* entryProducts[k] = m_i*m_j: same loop order as entry(i,j) */
    std::vector<algebra::monomialT>
    gramIndexT::computeEntryProducts(const monomialBasisT& mb) const {
        std::vector<algebra::monomialT> entryProducts;
        entryProducts.reserve(get_num_entries());

        for (size_t i = 0; i < basis_size; ++i) {
            for (size_t j = i; j < basis_size; ++j) {
                entryProducts.push_back(mb[i]*mb[j]);
            }
        }
        return(entryProducts);
    }

    /* products = entryProducts sorted, without repetitions */
    void
    gramIndexT::computeProducts(const std::vector<algebra::monomialT>& entryProducts) {
        products = entryProducts;
        std::sort(products.begin(), products.end());
        products.erase(std::unique(products.begin(), products.end()), products.end());
    }

    /* productOf[k] = position of m_i*m_j in products (always found) */
    void
    gramIndexT::computeProductOf(const std::vector<algebra::monomialT>& entryProducts) {
        productOf.reserve(entryProducts.size());

        for (const algebra::monomialT& mon : entryProducts) {
            auto it = std::lower_bound(products.begin(), products.end(), mon);
            productOf.push_back(static_cast<size_t>(it - products.begin()));
        }
    }

    /*
     * Lists the k's of each group, using productOf (k -> g).
     * groupStart[g] counts the entries before group g, so group g
     * occupies groupEntries[groupStart[g] .. groupStart[g+1]).
     * k runs in increasing order, so the k's of a group stay ascending.
     */
    void
    gramIndexT::computeGroups() {
        const size_t K = get_num_entries();
        const size_t M = get_num_products();

        groupStart.assign(M + 1, 0);
        for (size_t k = 0; k < K; ++k) {
            ++groupStart[productOf[k] + 1];
        }
        for (size_t g = 0; g < M; ++g) {
            groupStart[g + 1] += groupStart[g];
        }

        /* next[g] = next free position of group g in groupEntries */
        std::vector<size_t> next = groupStart;
        groupEntries.assign(K, 0);
        for (size_t k = 0; k < K; ++k) {
            groupEntries[next[productOf[k]]] = k;
            ++next[productOf[k]];
        }
    }

    void
    gramIndexT::computeMults() {
        multOf.assign(get_num_entries(), 2);
        for (size_t i = 0; i < basis_size; ++i) {
            multOf[entry(i,i)] = 1;
        }
    }

    /* cardinality[g] = sum of mult(k) over the k's with productOf[k] = g, g -> n(gamma) */
    void
    gramIndexT::computeCardinality() {
        cardinality.assign(get_num_products(), 0);
        for (size_t k = 0; k < get_num_entries(); ++k) {
            cardinality[productOf[k]] += multOf[k];
        }
    }

    size_t
    gramIndexT::get_basis_size() const {
        return(basis_size);
    }

    size_t
    gramIndexT::get_num_entries() const {
        return(basis_size * (basis_size + 1) / 2);
    }

    size_t
    gramIndexT::get_num_products() const {
        return(products.size());
    }

    size_t
    gramIndexT::entry(size_t i, size_t j) const {
        if (i > j) {
            std::swap(i, j);
        }
        return(i * basis_size - i * (i + 1) / 2 + j);
    }

    size_t
    gramIndexT::get_group(size_t k) const {
        return(productOf[k]);
    }

    size_t
    gramIndexT::get_group(size_t i, size_t j) const {
        return(get_group(entry(i, j)));
    }

    size_t
    gramIndexT::get_mult(size_t k) const {
        return(multOf[k]);
    }

    size_t
    gramIndexT::get_cardinality(size_t g) const {
        return(cardinality[g]);
    }

    const algebra::monomialT&
    gramIndexT::get_monomial(size_t g) const {
        return(products[g]);
    }

    size_t
    gramIndexT::group_begin(size_t g) const {
        return(groupStart[g]);
    }

    size_t
    gramIndexT::group_end(size_t g) const {
        return(groupStart[g + 1]);
    }

    size_t
    gramIndexT::get_entry(size_t pos) const {
        return(groupEntries[pos]);
    }

} // end namespace sos::gram
