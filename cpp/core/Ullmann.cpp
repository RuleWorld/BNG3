/*
 * Ullmann.cpp
 *
 *  Created on: May 12, 2010
 *      Author: justin
 *
 *
 * Ullman refinement algorithm
 *   J.R.Ullman, "An Algorithm for Subgraph Isomorphism"
 *   J.Assoc.Computing Machinery, 1976 (p34).
 */

#include "BNGcore.hpp"
#include "Ullmann.hpp"

#include <algorithm>
#include <cstring>
#include <utility>
#ifdef _MSC_VER
#include <intrin.h>
#endif

using namespace BNGcore;

namespace {

inline unsigned ctz64(uint64_t x) {
#ifdef _MSC_VER
    unsigned long idx = 0;
    _BitScanForward64(&idx, x);
    return static_cast<unsigned>(idx);
#else
    return static_cast<unsigned>(__builtin_ctzll(x));
#endif
}

inline bool isOptionalWildcardBond(const Node* node) {
    return node != nullptr &&
           node->in_degree() == 1 &&
           node->get_type().is_bond_type() &&
           node->get_state().is_wildcard();
}

inline bool isSingleSiteWildcardBond(const Node* node) {
    return node != nullptr &&
           node->in_degree() == 1 &&
           node->get_type().is_bond_type() &&
           (node->get_state().is_wildcard() || node->get_state() == BOUND_STATE);
}

// Thread-safe, zero-mutation Node* -> dense index lookup.
// Never mutates Node::index on const PatternGraph& Ga/Gb, preserving Nauty
// canonical vertex indices and preventing data races when multiple threads
// (e.g. BatchSsa worker OdeIntegrators) match against shared species graphs.
struct NodeIndexLookup {
    std::vector<std::pair<const Node*, size_t>> sorted;
    const std::vector<Node*>* linear = nullptr;

    explicit NodeIndexLookup(const std::vector<Node*>& nodes) {
        if (nodes.size() <= 16) {
            linear = &nodes;
            return;
        }
        sorted.reserve(nodes.size());
        for (size_t i = 0; i < nodes.size(); ++i) {
            sorted.emplace_back(nodes[i], i);
        }
        std::sort(sorted.begin(), sorted.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
    }

    int find(const Node* node) const {
        if (linear != nullptr) {
            const auto& v = *linear;
            for (size_t i = 0; i < v.size(); ++i) {
                if (v[i] == node) return static_cast<int>(i);
            }
            return -1;
        }
        auto it = std::lower_bound(
            sorted.begin(), sorted.end(), node,
            [](const auto& entry, const Node* key) { return entry.first < key; });
        if (it != sorted.end() && it->first == node) {
            return static_cast<int>(it->second);
        }
        return -1;
    }
};

} // namespace


/////////////////
// UllmannBase //
/////////////////

UllmannBase::UllmannBase ( const PatternGraph & _Ga, const PatternGraph & _Gb )
  : Ga( _Ga ),
    Gb( _Gb ),
    pa( Ga.size() ),
    pb( Gb.size() ),
    nWords( (pb + 63) / 64 )
{
    // Row order for the M matrix, fixed to the pattern graph's own node order.
    rowOrder.reserve(pa);
    for (node_const_iter_t row = Ga.begin(); row != Ga.end(); ++row) {
        rowOrder.push_back(*row);
    }
}

UllmannBase::~UllmannBase ( )
{
}

// precompute dense Ga adjacency lists [0..pa-1] and mandatory sibling bonds
void
UllmannBase::build_ga_adjacency ( )
{
    if ( ga_adj_built ) return;
    ga_out_adj.assign( pa, {} );
    ga_in_adj.assign( pa, {} );
    row_wildcard_bond.assign( pa, 0 );
    row_sibling_bonds.assign( pa, {} );

    const NodeIndexLookup ga_lookup( rowOrder );

    for ( size_t i = 0; i < pa; ++i )
    {
        Node * node_a = rowOrder[i];
        for ( auto it = node_a->edges_out_begin(); it != node_a->edges_out_end(); ++it )
        {
            const int idx = ga_lookup.find( *it );
            if ( idx >= 0 )
                ga_out_adj[i].push_back( static_cast<size_t>(idx) );
        }
        for ( auto it = node_a->edges_in_begin(); it != node_a->edges_in_end(); ++it )
        {
            const int idx = ga_lookup.find( *it );
            if ( idx >= 0 )
                ga_in_adj[i].push_back( static_cast<size_t>(idx) );
        }

        const bool wildcard_bond = isSingleSiteWildcardBond( node_a );
        row_wildcard_bond[i] = wildcard_bond ? 1 : 0;

        // Multiple mandatory bond nodes attached to the SAME pattern component
        // (e.g. b!1!+ or b!+!+) still require distinct target bond nodes,
        // whereas an optional wildcard bond (`!?`) represents zero-or-more
        // extra bonds and may share a sibling bond's target.
        if ( node_a->get_type().is_bond_type() && !isOptionalWildcardBond( node_a ) )
        {
            for ( auto ci = node_a->edges_in_begin(); ci != node_a->edges_in_end(); ++ci )
            {
                Node * parentComp = *ci;
                if ( parentComp->out_degree() <= 1 ) continue;
                for ( auto e = parentComp->edges_out_begin(); e != parentComp->edges_out_end(); ++e )
                {
                    Node * sibling = *e;
                    if ( sibling == node_a ) continue;
                    if ( !sibling->get_type().is_bond_type() ) continue;
                    if ( isOptionalWildcardBond( sibling ) ) continue;
                    const int sidx = ga_lookup.find( sibling );
                    if ( sidx >= 0 && static_cast<size_t>(sidx) < i )
                    {
                        // Only earlier rows can already be assigned in cur_map at depth i.
                        row_sibling_bonds[i].push_back( static_cast<size_t>(sidx) );
                    }
                }
            }
        }
    }

    ga_adj_built = true;
}


//////////////////
// UllmannSGIso //
//////////////////

bool
UllmannSGIso::sibling_bond_uses_target ( size_t row_idx, const Node * target ) const
{
    for ( size_t sib : row_sibling_bonds[row_idx] )
    {
        if ( cur_map[sib] == target ) return true;
    }
    return false;
}

Map
UllmannSGIso::materialize_map ( ) const
{
    Map out;
    out.set_source_graph( const_cast<PatternGraph*>(&Ga) );
    out.set_target_graph( const_cast<PatternGraph*>(&Gb) );
    for ( size_t i = 0; i < pa; ++i )
    {
        out.insert( rowOrder[i], cur_map[i] );
    }
    return out;
}

void
UllmannSGIso::build_gb_adjacency ( )
{
    gb_out_bits.assign( pb * nWords, 0ULL );
    gb_in_bits.assign( pb * nWords, 0ULL );

    const NodeIndexLookup gb_lookup( gb_nodes );

    for ( size_t b = 0; b < pb; ++b )
    {
        const Node * node_b = gb_nodes[b];
        uint64_t * out_row = gb_out_bits.data() + b * nWords;
        for ( auto it = node_b->edges_out_begin(); it != node_b->edges_out_end(); ++it )
        {
            const int idx = gb_lookup.find( *it );
            if ( idx >= 0 )
                out_row[static_cast<size_t>(idx) >> 6] |= (1ULL << (static_cast<size_t>(idx) & 63));
        }
        uint64_t * in_row = gb_in_bits.data() + b * nWords;
        for ( auto it = node_b->edges_in_begin(); it != node_b->edges_in_end(); ++it )
        {
            const int idx = gb_lookup.find( *it );
            if ( idx >= 0 )
                in_row[static_cast<size_t>(idx) >> 6] |= (1ULL << (static_cast<size_t>(idx) & 63));
        }
    }
}

bool
UllmannSGIso::build_M0 ( )
{
    if ( pb == 0 ) return false;

    gb_nodes.clear();
    gb_nodes.reserve( pb );
    for ( node_const_iter_t it = Gb.begin(); it != Gb.end(); ++it )
    {
        gb_nodes.push_back( *it );
    }

    M_bits.assign( pa * nWords, 0ULL );
    std::vector< std::pair<const NodeType *, bool> > type_verdict;

    auto fill_row = [&]( size_t i ) -> bool {
        Node * node_a = rowOrder[i];
        const size_t in_deg_a = node_a->in_degree();
        const size_t out_deg_a = node_a->out_degree();
        size_t required_out_deg_a = out_deg_a;
        if ( out_deg_a > 1 )
        {
            size_t optional_wildcards = 0;
            for ( auto e = node_a->edges_out_begin(); e != node_a->edges_out_end(); ++e )
            {
                if ( isOptionalWildcardBond( *e ) ) ++optional_wildcards;
            }
            if ( optional_wildcards > 0 )
            {
                required_out_deg_a = (out_deg_a > optional_wildcards)
                    ? (out_deg_a - optional_wildcards)
                    : 1;
            }
        }

        const NodeType * type_a = &node_a->get_type();
        const bool a_is_bond = type_a->is_bond_type();
        uint64_t * row_bits = M_bits.data() + i * nWords;
        bool any_match = false;

        type_verdict.clear();
        for ( size_t b = 0; b < pb; ++b )
        {
            const Node * node_b = gb_nodes[b];
            if ( in_deg_a > node_b->in_degree() || required_out_deg_a > node_b->out_degree() )
                continue;

            const NodeType * type_b = &node_b->get_type();
            bool type_equal = false;
            if ( type_b == type_a )
            {
                type_equal = true;
            }
            else if ( type_b->is_bond_type() != a_is_bond )
            {
                continue;
            }
            else
            {
                bool type_seen = false;
                for ( const auto & v : type_verdict )
                {
                    if ( v.first == type_b )
                    {
                        type_equal = v.second;
                        type_seen = true;
                        break;
                    }
                }
                if ( !type_seen )
                {
                    type_equal = (*type_a == *type_b);
                    type_verdict.emplace_back( type_b, type_equal );
                }
            }
            if ( !type_equal ) continue;

            if ( node_a->matches_without_type_check( *node_b ) )
            {
                row_bits[b >> 6] |= (1ULL << (b & 63));
                any_match = true;
            }
        }
        return any_match;
    };

    // Evaluate selective rows first (non-wildcard components and bond nodes)
    // so infeasible (pattern, target) pairs bail out immediately.
    for ( size_t i = 0; i < pa; ++i )
    {
        const Node * na = rowOrder[i];
        if ( na->in_degree() > 0 && !na->get_state().is_wildcard() )
        {
            if ( !fill_row( i ) ) return false;
        }
    }
    for ( size_t i = 0; i < pa; ++i )
    {
        const Node * na = rowOrder[i];
        if ( !(na->in_degree() > 0 && !na->get_state().is_wildcard()) )
        {
            if ( !fill_row( i ) ) return false;
        }
    }
    return true;
}

bool
UllmannSGIso::refine_M_1w ( )
{
    uint64_t * rows = M_bits.data();
    const uint64_t * out_bits = gb_out_bits.data();
    const uint64_t * in_bits = gb_in_bits.data();

    bool converged = false;
    while ( !converged )
    {
        converged = true;
        for ( size_t row_idx = 0; row_idx < pa; ++row_idx )
        {
            const uint64_t row = rows[row_idx];
            const auto & outs = ga_out_adj[row_idx];
            const auto & ins = ga_in_adj[row_idx];
            if ( outs.empty() && ins.empty() ) continue;

            uint64_t kept = 0;
            uint64_t rem = row;
            while ( rem )
            {
                const unsigned b = ctz64( rem );
                rem &= rem - 1;
                bool ok = true;
                const uint64_t b_out = out_bits[b];
                for ( size_t adj_idx : outs )
                {
                    if ( (b_out & rows[adj_idx]) == 0 ) { ok = false; break; }
                }
                if ( ok )
                {
                    const uint64_t b_in = in_bits[b];
                    for ( size_t adj_idx : ins )
                    {
                        if ( (b_in & rows[adj_idx]) == 0 ) { ok = false; break; }
                    }
                }
                if ( ok ) kept |= (1ULL << b);
            }
            if ( kept == 0 ) return false;
            if ( kept != row )
            {
                rows[row_idx] = kept;
                converged = false;
            }
        }
    }
    return true;
}

bool
UllmannSGIso::refine_M_mw ( )
{
    uint64_t * rows = M_bits.data();
    const uint64_t * out_bits = gb_out_bits.data();
    const uint64_t * in_bits = gb_in_bits.data();

    auto intersects = [this]( const uint64_t * a, const uint64_t * b ) -> bool {
        for ( size_t w = 0; w < nWords; ++w )
        {
            if ( (a[w] & b[w]) != 0 ) return true;
        }
        return false;
    };

    bool converged = false;
    while ( !converged )
    {
        converged = true;
        for ( size_t row_idx = 0; row_idx < pa; ++row_idx )
        {
            const auto & outs = ga_out_adj[row_idx];
            const auto & ins = ga_in_adj[row_idx];
            if ( outs.empty() && ins.empty() ) continue;

            uint64_t * row_ptr = rows + row_idx * nWords;
            bool any_kept = false;
            bool changed = false;

            for ( size_t w = 0; w < nWords; ++w )
            {
                const uint64_t word = row_ptr[w];
                if ( word == 0 ) continue;
                uint64_t kept = 0;
                uint64_t rem = word;
                while ( rem )
                {
                    const unsigned bit = ctz64( rem );
                    rem &= rem - 1;
                    const size_t b = (w << 6) + bit;
                    bool ok = true;
                    const uint64_t * b_out = out_bits + b * nWords;
                    for ( size_t adj_idx : outs )
                    {
                        if ( !intersects( b_out, rows + adj_idx * nWords ) ) { ok = false; break; }
                    }
                    if ( ok )
                    {
                        const uint64_t * b_in = in_bits + b * nWords;
                        for ( size_t adj_idx : ins )
                        {
                            if ( !intersects( b_in, rows + adj_idx * nWords ) ) { ok = false; break; }
                        }
                    }
                    if ( ok ) kept |= (1ULL << bit);
                }
                if ( kept != 0 ) any_kept = true;
                if ( kept != word )
                {
                    row_ptr[w] = kept;
                    changed = true;
                }
            }
            if ( !any_kept ) return false;
            if ( changed ) converged = false;
        }
    }
    return true;
}

template <bool SingleWord>
size_t
UllmannSGIso::next_node_impl ( size_t d, List <Map> & maps )
{
    size_t num_sg_iso = 0;
    const size_t matrixWords = SingleWord ? pa : (pa * nWords);
    uint64_t * snap = M_stack.data() + d * matrixWords;
    std::memcpy( snap, M_bits.data(), matrixWords * sizeof(uint64_t) );

    const bool wildcard_bond = (row_wildcard_bond[d] != 0);
    const bool check_siblings = !row_sibling_bonds[d].empty();

    if constexpr ( SingleWord )
    {
        uint64_t avail = wildcard_bond ? M_bits[d] : (M_bits[d] & ~used_bits[0]);
        while ( avail )
        {
            const unsigned b = ctz64( avail );
            avail &= avail - 1;
            Node * node_b = gb_nodes[b];
            if ( check_siblings && sibling_bond_uses_target( d, node_b ) )
                continue;

            M_bits[d] = (1ULL << b);
            if ( refine_M_1w() )
            {
                cur_map[d] = node_b;
                if ( !wildcard_bond ) used_bits[0] |= (1ULL << b);

                if ( d + 1 < pa )
                {
                    num_sg_iso += next_node_impl<true>( d + 1, maps );
                }
                else
                {
                    maps.push_back( materialize_map() );
                    ++num_sg_iso;
                    ++found_maps_;
                }

                cur_map[d] = nullptr;
                if ( !wildcard_bond ) used_bits[0] &= ~(1ULL << b);
                if ( max_maps_ > 0 && found_maps_ >= max_maps_ )
                    break;
            }
            if ( avail == 0 ) break;
            std::memcpy( M_bits.data(), snap, matrixWords * sizeof(uint64_t) );
        }
    }
    else
    {
        const uint64_t * snap_row = snap + d * nWords;
        // Count remaining candidates lazily by checking if any later word has set bits
        for ( size_t w = 0; w < nWords; ++w )
        {
            uint64_t avail = wildcard_bond ? snap_row[w] : (snap_row[w] & ~used_bits[w]);
            while ( avail )
            {
                const unsigned bit = ctz64( avail );
                avail &= avail - 1;
                const size_t b = (w << 6) + bit;
                Node * node_b = gb_nodes[b];
                if ( check_siblings && sibling_bond_uses_target( d, node_b ) )
                    continue;

                std::memcpy( M_bits.data(), snap, matrixWords * sizeof(uint64_t) );
                uint64_t * cur_row = M_bits.data() + d * nWords;
                std::memset( cur_row, 0, nWords * sizeof(uint64_t) );
                cur_row[w] = (1ULL << bit);

                if ( refine_M_mw() )
                {
                    cur_map[d] = node_b;
                    if ( !wildcard_bond ) used_bits[w] |= (1ULL << bit);

                    if ( d + 1 < pa )
                    {
                        num_sg_iso += next_node_impl<false>( d + 1, maps );
                    }
                    else
                    {
                        maps.push_back( materialize_map() );
                        ++num_sg_iso;
                        ++found_maps_;
                    }

                    cur_map[d] = nullptr;
                    if ( !wildcard_bond ) used_bits[w] &= ~(1ULL << bit);
                    if ( max_maps_ > 0 && found_maps_ >= max_maps_ )
                        return num_sg_iso;
                }
            }
        }
    }

    return num_sg_iso;
}

template <bool SingleWord>
bool
UllmannSGIso::next_node_first_impl ( size_t d, const std::function<bool(const Map&)> & accept )
{
    const size_t matrixWords = SingleWord ? pa : (pa * nWords);
    uint64_t * snap = M_stack.data() + d * matrixWords;
    std::memcpy( snap, M_bits.data(), matrixWords * sizeof(uint64_t) );

    const bool wildcard_bond = (row_wildcard_bond[d] != 0);
    const bool check_siblings = !row_sibling_bonds[d].empty();

    if constexpr ( SingleWord )
    {
        uint64_t avail = wildcard_bond ? M_bits[d] : (M_bits[d] & ~used_bits[0]);
        while ( avail )
        {
            const unsigned b = ctz64( avail );
            avail &= avail - 1;
            Node * node_b = gb_nodes[b];
            if ( check_siblings && sibling_bond_uses_target( d, node_b ) )
                continue;

            M_bits[d] = (1ULL << b);
            bool found = false;
            if ( refine_M_1w() )
            {
                cur_map[d] = node_b;
                if ( !wildcard_bond ) used_bits[0] |= (1ULL << b);

                if ( d + 1 < pa )
                {
                    found = next_node_first_impl<true>( d + 1, accept );
                }
                else
                {
                    found = accept( materialize_map() );
                }

                cur_map[d] = nullptr;
                if ( !wildcard_bond ) used_bits[0] &= ~(1ULL << b);
            }
            if ( found ) return true;
            if ( avail == 0 ) break;
            std::memcpy( M_bits.data(), snap, matrixWords * sizeof(uint64_t) );
        }
    }
    else
    {
        const uint64_t * snap_row = snap + d * nWords;
        for ( size_t w = 0; w < nWords; ++w )
        {
            uint64_t avail = wildcard_bond ? snap_row[w] : (snap_row[w] & ~used_bits[w]);
            while ( avail )
            {
                const unsigned bit = ctz64( avail );
                avail &= avail - 1;
                const size_t b = (w << 6) + bit;
                Node * node_b = gb_nodes[b];
                if ( check_siblings && sibling_bond_uses_target( d, node_b ) )
                    continue;

                std::memcpy( M_bits.data(), snap, matrixWords * sizeof(uint64_t) );
                uint64_t * cur_row = M_bits.data() + d * nWords;
                std::memset( cur_row, 0, nWords * sizeof(uint64_t) );
                cur_row[w] = (1ULL << bit);

                bool found = false;
                if ( refine_M_mw() )
                {
                    cur_map[d] = node_b;
                    if ( !wildcard_bond ) used_bits[w] |= (1ULL << bit);

                    if ( d + 1 < pa )
                    {
                        found = next_node_first_impl<false>( d + 1, accept );
                    }
                    else
                    {
                        found = accept( materialize_map() );
                    }

                    cur_map[d] = nullptr;
                    if ( !wildcard_bond ) used_bits[w] &= ~(1ULL << bit);
                }
                if ( found ) return true;
            }
        }
    }

    return false;
}

size_t
UllmannSGIso::find_maps ( List <Map> & maps )
{
    if ( pa == 0 || pb == 0 ) return 0;

    if ( !build_M0() ) return 0;

    build_ga_adjacency();
    build_gb_adjacency();

    const bool single_word = (nWords == 1);
    if ( single_word ? !refine_M_1w() : !refine_M_mw() ) return 0;

    cur_map.assign( pa, nullptr );
    used_bits.assign( nWords, 0ULL );
    M_stack.resize( pa * pa * nWords );
    found_maps_ = 0;

    return single_word ? next_node_impl<true>( 0, maps )
                       : next_node_impl<false>( 0, maps );
}

bool
UllmannSGIso::find_first_map ( const std::function<bool(const Map&)> & accept )
{
    if ( pa == 0 || pb == 0 ) return false;

    if ( !build_M0() ) return false;

    build_ga_adjacency();
    build_gb_adjacency();

    const bool single_word = (nWords == 1);
    if ( single_word ? !refine_M_1w() : !refine_M_mw() ) return false;

    cur_map.assign( pa, nullptr );
    used_bits.assign( nWords, 0ULL );
    M_stack.resize( pa * pa * nWords );

    return single_word ? next_node_first_impl<true>( 0, accept )
                       : next_node_first_impl<false>( 0, accept );
}
