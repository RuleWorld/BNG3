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

UllmannBase::UllmannBase ( const PatternGraph & _Ga )
  : Ga( _Ga ),
    Gb_ptr( nullptr ),
    pa( Ga.size() ),
    pb( 0 ),
    nWords( 0 ),
    rowOrder( Ga.node_vector() )
{
}

UllmannBase::UllmannBase ( const PatternGraph & _Ga, const PatternGraph & _Gb )
  : Ga( _Ga ),
    Gb_ptr( &_Gb ),
    pa( Ga.size() ),
    pb( _Gb.size() ),
    nWords( (_Gb.size() + 63) / 64 ),
    rowOrder( Ga.node_vector() )
{
}

UllmannBase::~UllmannBase ( )
{
}

void
UllmannBase::build_ga_metadata ( )
{
    if ( ga_meta_built ) return;
    row_in_deg.resize( pa );
    row_req_out_deg.resize( pa );
    row_type.resize( pa );
    row_type_hash.resize( pa );
    row_state_type.resize( pa );
    row_label_state.assign( pa, nullptr );
    row_match_kind.assign( pa, 0 );
    row_eval_order.clear();
    row_eval_order.reserve( pa );

    std::vector<size_t> deferred_rows;
    deferred_rows.reserve( pa );

    for ( size_t i = 0; i < pa; ++i )
    {
        const Node * node_a = rowOrder[i];
        const size_t in_deg_a = node_a->in_degree();
        const size_t out_deg_a = node_a->out_degree();
        size_t req_out = out_deg_a;
        if ( out_deg_a > 1 )
        {
            size_t optional_wildcards = 0;
            for ( auto e = node_a->edges_out_begin(); e != node_a->edges_out_end(); ++e )
            {
                if ( isOptionalWildcardBond( *e ) ) ++optional_wildcards;
            }
            if ( optional_wildcards > 0 )
            {
                req_out = (out_deg_a > optional_wildcards)
                    ? (out_deg_a - optional_wildcards)
                    : 1;
            }
        }
        const NodeType * ta = &node_a->get_type();
        const State & sa = node_a->get_state();
        row_in_deg[i] = in_deg_a;
        row_req_out_deg[i] = req_out;
        row_type[i] = ta;
        row_type_hash[i] = ta->type_hash();
        row_state_type[i] = &sa.get_type();

        const bool simple_node = node_a->get_compartment().empty() && !node_a->requires_any_bond();
        if ( simple_node )
        {
            if ( sa.is_wildcard() || sa.isNullState() )
            {
                row_match_kind[i] = 1;
            }
            else if ( const auto * ls = sa.asLabelState() )
            {
                row_match_kind[i] = 2;
                row_label_state[i] = ls;
            }
        }

        if ( in_deg_a > 0 && !sa.is_wildcard() )
            row_eval_order.push_back( i );
        else
            deferred_rows.push_back( i );
    }
    row_eval_order.insert( row_eval_order.end(), deferred_rows.begin(), deferred_rows.end() );
    ga_meta_built = true;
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
    ga_has_edges = false;

    const NodeIndexLookup ga_lookup( rowOrder );

    for ( size_t i = 0; i < pa; ++i )
    {
        Node * node_a = rowOrder[i];
        for ( auto it = node_a->edges_out_begin(); it != node_a->edges_out_end(); ++it )
        {
            const int idx = ga_lookup.find( *it );
            if ( idx >= 0 )
            {
                ga_out_adj[i].push_back( static_cast<size_t>(idx) );
                ga_has_edges = true;
            }
        }
        for ( auto it = node_a->edges_in_begin(); it != node_a->edges_in_end(); ++it )
        {
            const int idx = ga_lookup.find( *it );
            if ( idx >= 0 )
            {
                ga_in_adj[i].push_back( static_cast<size_t>(idx) );
                ga_has_edges = true;
            }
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

void
UllmannSGIso::reset_target ( const PatternGraph & newGb )
{
    Gb_ptr = &newGb;
    pb = newGb.size();
    nWords = (pb + 63) / 64;
    constraints_.clear();
}

void
UllmannSGIso::constrain_node ( const Node * pattern_node, const Node * target_node )
{
    for ( size_t i = 0; i < pa; ++i )
    {
        if ( rowOrder[i] == pattern_node )
        {
            constraints_.emplace_back( i, target_node );
            return;
        }
    }
}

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
    out.set_target_graph( const_cast<PatternGraph*>(Gb_ptr) );
    for ( size_t i = 0; i < pa; ++i )
    {
        out.insert( rowOrder[i], cur_map[i] );
    }
    return out;
}

void
UllmannSGIso::build_gb_adjacency ( )
{
    const auto & adj = Gb_ptr->match_index().ensure_adjacency( Gb_ptr->node_vector() );
    gb_out_bits_ptr = adj.out_data();
    gb_in_bits_ptr = adj.in_data();
}

bool
UllmannSGIso::build_M0 ( )
{
    if ( Gb_ptr == nullptr || pb == 0 ) return false;

    build_ga_metadata();
    const auto & gidx = Gb_ptr->match_index();

    const size_t mat_words = pa * nWords;
    if ( M_bits.size() < mat_words ) M_bits.resize( mat_words );
    if ( nWords > 1 )
    {
        std::memset( M_bits.data(), 0, mat_words * sizeof(uint64_t) );
    }

    auto find_constraint = [&]( size_t row_idx ) -> const Node * {
        for ( const auto & c : constraints_ )
        {
            if ( c.first == row_idx ) return c.second;
        }
        return nullptr;
    };

    const auto * entries = gidx.entries.data();
    const bool single_word = (nWords == 1);

    auto fill_row = [&]( size_t i ) -> bool {
        const Node * node_a = rowOrder[i];
        const size_t in_deg_a = row_in_deg[i];
        const size_t required_out_deg_a = row_req_out_deg[i];
        const NodeType * type_a = row_type[i];
        const uint64_t type_hash_a = row_type_hash[i];
        const StateType * state_type_a = row_state_type[i];
        const uint8_t match_kind = row_match_kind[i];
        const LabelState * label_state_a = row_label_state[i];

        const auto * bucket = gidx.find_bucket( type_hash_a );
        if ( bucket == nullptr ) return false;

        const uint32_t start = bucket->start;
        const uint32_t end = bucket->end;
        const bool uniform_same_type = (bucket->uniform_type == type_a);

        auto node_matches = [&]( const Node * node_b ) -> bool {
            if ( match_kind == 1 )
            {
                if ( &node_b->get_state().get_type() == state_type_a ) return true;
            }
            else if ( match_kind == 2 )
            {
                const State & sb = node_b->get_state();
                if ( &sb == label_state_a ) return true;
                if ( &sb.get_type() == state_type_a )
                    return label_state_a->equals_same_type( static_cast<const LabelState &>(sb) );
            }
            return node_a->matches_without_type_check( *node_b );
        };

        if ( !constraints_.empty() )
        {
            if ( const Node * pinned = find_constraint( i ) )
            {
                for ( uint32_t k = start; k < end; ++k )
                {
                    const auto & ent = entries[k];
                    if ( ent.node != pinned ) continue;
                    if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                        return false;
                    if ( !uniform_same_type && ent.type != type_a && !type_a->equals_slow( *ent.type ) )
                        return false;
                    if ( !node_matches( pinned ) )
                        return false;
                    const uint32_t b = ent.b_idx;
                    if ( single_word )
                        M_bits[i] = (1ULL << b);
                    else
                        M_bits[i * nWords + (b >> 6)] |= (1ULL << (b & 63));
                    return true;
                }
                return false;
            }
        }

        if ( single_word )
        {
            uint64_t mask = 0;
            if ( uniform_same_type )
            {
                if ( match_kind == 1 )
                {
                    for ( uint32_t k = start; k < end; ++k )
                    {
                        const auto & ent = entries[k];
                        if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                            continue;
                        if ( &ent.node->get_state().get_type() == state_type_a ||
                             node_a->matches_without_type_check( *ent.node ) )
                        {
                            mask |= (1ULL << ent.b_idx);
                        }
                    }
                }
                else if ( match_kind == 2 )
                {
                    if ( label_state_a == &BOUND_STATE || label_state_a == &UNBOUND_STATE )
                    {
                        const State * other_bond = (label_state_a == &BOUND_STATE)
                            ? static_cast<const State*>(&UNBOUND_STATE)
                            : static_cast<const State*>(&BOUND_STATE);
                        for ( uint32_t k = start; k < end; ++k )
                        {
                            const auto & ent = entries[k];
                            if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                                continue;
                            const State & sb = ent.node->get_state();
                            if ( &sb == label_state_a )
                            {
                                mask |= (1ULL << ent.b_idx);
                            }
                            else if ( &sb != other_bond )
                            {
                                if ( (&sb.get_type() == state_type_a)
                                     ? label_state_a->equals_same_type( static_cast<const LabelState &>(sb) )
                                     : node_a->matches_without_type_check( *ent.node ) )
                                {
                                    mask |= (1ULL << ent.b_idx);
                                }
                            }
                        }
                    }
                    else
                    {
                        for ( uint32_t k = start; k < end; ++k )
                        {
                            const auto & ent = entries[k];
                            if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                                continue;
                            const State & sb = ent.node->get_state();
                            if ( &sb == label_state_a ||
                                 ((&sb.get_type() == state_type_a)
                                  ? label_state_a->equals_same_type( static_cast<const LabelState &>(sb) )
                                  : node_a->matches_without_type_check( *ent.node )) )
                            {
                                mask |= (1ULL << ent.b_idx);
                            }
                        }
                    }
                }
                else
                {
                    for ( uint32_t k = start; k < end; ++k )
                    {
                        const auto & ent = entries[k];
                        if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                            continue;
                        if ( node_a->matches_without_type_check( *ent.node ) )
                            mask |= (1ULL << ent.b_idx);
                    }
                }
            }
            else
            {
                for ( uint32_t k = start; k < end; ++k )
                {
                    const auto & ent = entries[k];
                    if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                        continue;
                    if ( ent.type != type_a && !type_a->equals_slow( *ent.type ) )
                        continue;
                    if ( node_matches( ent.node ) )
                        mask |= (1ULL << ent.b_idx);
                }
            }
            M_bits[i] = mask;
            return mask != 0;
        }

        uint64_t * row_bits = M_bits.data() + i * nWords;
        bool any_match = false;
        for ( uint32_t k = start; k < end; ++k )
        {
            const auto & ent = entries[k];
            if ( in_deg_a > ent.in_deg || required_out_deg_a > ent.out_deg )
                continue;
            if ( !uniform_same_type && ent.type != type_a && !type_a->equals_slow( *ent.type ) )
                continue;
            if ( node_matches( ent.node ) )
            {
                const uint32_t b = ent.b_idx;
                row_bits[b >> 6] |= (1ULL << (b & 63));
                any_match = true;
            }
        }
        return any_match;
    };

    // Check constrained rows first for fastest infeasible bail-out.
    if ( !constraints_.empty() )
    {
        for ( const auto & c : constraints_ )
        {
            if ( !fill_row( c.first ) ) return false;
        }
        for ( size_t row_idx : row_eval_order )
        {
            if ( find_constraint( row_idx ) != nullptr ) continue;
            if ( !fill_row( row_idx ) ) return false;
        }
        return true;
    }

    for ( size_t row_idx : row_eval_order )
    {
        if ( !fill_row( row_idx ) ) return false;
    }
    return true;
}

bool
UllmannSGIso::refine_M_1w ( int seed_row )
{
    uint64_t * rows = M_bits.data();
    const uint64_t * out_bits = gb_out_bits_ptr;
    const uint64_t * in_bits = gb_in_bits_ptr;

    if ( pa <= 64 )
    {
        uint64_t dirty = 0;
        if ( seed_row < 0 )
        {
            for ( size_t r = 0; r < pa; ++r )
            {
                if ( !ga_out_adj[r].empty() || !ga_in_adj[r].empty() )
                    dirty |= (1ULL << r);
            }
        }
        else
        {
            const size_t sr = static_cast<size_t>(seed_row);
            for ( size_t nb : ga_out_adj[sr] ) dirty |= (1ULL << nb);
            for ( size_t nb : ga_in_adj[sr] ) dirty |= (1ULL << nb);
        }

        while ( dirty )
        {
            const unsigned row_idx = ctz64( dirty );
            dirty &= dirty - 1;

            const auto & outs = ga_out_adj[row_idx];
            const auto & ins = ga_in_adj[row_idx];
            const uint64_t orig_row = rows[row_idx];
            uint64_t row = orig_row;

            // Fast singleton-neighbor pruning: O(1) bitwise AND per singleton neighbor.
            bool has_non_singleton = false;
            for ( size_t adj_idx : outs )
            {
                const uint64_t adj_row = rows[adj_idx];
                if ( (adj_row & (adj_row - 1)) == 0 )
                {
                    row &= in_bits[ctz64( adj_row )];
                    if ( row == 0 ) return false;
                }
                else
                {
                    has_non_singleton = true;
                }
            }
            for ( size_t adj_idx : ins )
            {
                const uint64_t adj_row = rows[adj_idx];
                if ( (adj_row & (adj_row - 1)) == 0 )
                {
                    row &= out_bits[ctz64( adj_row )];
                    if ( row == 0 ) return false;
                }
                else
                {
                    has_non_singleton = true;
                }
            }

            uint64_t kept = row;
            if ( has_non_singleton )
            {
                kept = 0;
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
            }

            if ( kept != orig_row )
            {
                rows[row_idx] = kept;
                for ( size_t nb : outs ) dirty |= (1ULL << nb);
                for ( size_t nb : ins ) dirty |= (1ULL << nb);
            }
        }
        return true;
    }

    // General pa > 64 fallback (rare for 1-word target since pa > pb would fail M0 unless wildcards).
    dirty_rows.assign( pa, 0 );
    bool any_dirty = false;
    if ( seed_row < 0 )
    {
        for ( size_t r = 0; r < pa; ++r )
        {
            if ( !ga_out_adj[r].empty() || !ga_in_adj[r].empty() )
            {
                dirty_rows[r] = 1;
                any_dirty = true;
            }
        }
    }
    else
    {
        const size_t sr = static_cast<size_t>(seed_row);
        for ( size_t nb : ga_out_adj[sr] ) { dirty_rows[nb] = 1; any_dirty = true; }
        for ( size_t nb : ga_in_adj[sr] ) { dirty_rows[nb] = 1; any_dirty = true; }
    }

    while ( any_dirty )
    {
        any_dirty = false;
        for ( size_t row_idx = 0; row_idx < pa; ++row_idx )
        {
            if ( !dirty_rows[row_idx] ) continue;
            dirty_rows[row_idx] = 0;
            const auto & outs = ga_out_adj[row_idx];
            const auto & ins = ga_in_adj[row_idx];
            const uint64_t orig_row = rows[row_idx];
            uint64_t row = orig_row;
            bool has_non_singleton = false;
            for ( size_t adj_idx : outs )
            {
                const uint64_t adj_row = rows[adj_idx];
                if ( (adj_row & (adj_row - 1)) == 0 )
                {
                    row &= in_bits[ctz64( adj_row )];
                    if ( row == 0 ) return false;
                }
                else has_non_singleton = true;
            }
            for ( size_t adj_idx : ins )
            {
                const uint64_t adj_row = rows[adj_idx];
                if ( (adj_row & (adj_row - 1)) == 0 )
                {
                    row &= out_bits[ctz64( adj_row )];
                    if ( row == 0 ) return false;
                }
                else has_non_singleton = true;
            }
            uint64_t kept = row;
            if ( has_non_singleton )
            {
                kept = 0;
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
            }
            if ( kept != orig_row )
            {
                rows[row_idx] = kept;
                for ( size_t nb : outs ) { dirty_rows[nb] = 1; any_dirty = true; }
                for ( size_t nb : ins ) { dirty_rows[nb] = 1; any_dirty = true; }
            }
        }
    }
    return true;
}

bool
UllmannSGIso::refine_M_mw ( int seed_row )
{
    uint64_t * rows = M_bits.data();
    const uint64_t * out_bits = gb_out_bits_ptr;
    const uint64_t * in_bits = gb_in_bits_ptr;

    auto find_singleton = [this]( const uint64_t * r ) -> int {
        int found = -1;
        for ( size_t w = 0; w < nWords; ++w )
        {
            const uint64_t v = r[w];
            if ( v == 0 ) continue;
            if ( found != -1 || (v & (v - 1)) != 0 ) return -1;
            found = static_cast<int>((w << 6) + ctz64( v ));
        }
        return found;
    };

    auto intersects = [this]( const uint64_t * a, const uint64_t * b ) -> bool {
        for ( size_t w = 0; w < nWords; ++w )
        {
            if ( (a[w] & b[w]) != 0 ) return true;
        }
        return false;
    };

    auto process_row = [&]( size_t row_idx, bool & changed ) -> bool {
        const auto & outs = ga_out_adj[row_idx];
        const auto & ins = ga_in_adj[row_idx];
        uint64_t * row_ptr = rows + row_idx * nWords;
        changed = false;

        // Fast singleton-neighbor pruning first: O(nWords) bitwise AND per singleton.
        bool has_non_singleton = false;
        for ( size_t adj_idx : outs )
        {
            const int u = find_singleton( rows + adj_idx * nWords );
            if ( u >= 0 )
            {
                const uint64_t * u_in = in_bits + static_cast<size_t>(u) * nWords;
                uint64_t any = 0;
                for ( size_t w = 0; w < nWords; ++w )
                {
                    const uint64_t nw = row_ptr[w] & u_in[w];
                    if ( nw != row_ptr[w] ) { row_ptr[w] = nw; changed = true; }
                    any |= nw;
                }
                if ( any == 0 ) return false;
            }
            else
            {
                has_non_singleton = true;
            }
        }
        for ( size_t adj_idx : ins )
        {
            const int u = find_singleton( rows + adj_idx * nWords );
            if ( u >= 0 )
            {
                const uint64_t * u_out = out_bits + static_cast<size_t>(u) * nWords;
                uint64_t any = 0;
                for ( size_t w = 0; w < nWords; ++w )
                {
                    const uint64_t nw = row_ptr[w] & u_out[w];
                    if ( nw != row_ptr[w] ) { row_ptr[w] = nw; changed = true; }
                    any |= nw;
                }
                if ( any == 0 ) return false;
            }
            else
            {
                has_non_singleton = true;
            }
        }

        if ( !has_non_singleton ) return true;

        bool any_kept = false;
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
        return any_kept;
    };

    if ( pa <= 64 )
    {
        uint64_t dirty = 0;
        if ( seed_row < 0 )
        {
            for ( size_t r = 0; r < pa; ++r )
            {
                if ( !ga_out_adj[r].empty() || !ga_in_adj[r].empty() )
                    dirty |= (1ULL << r);
            }
        }
        else
        {
            const size_t sr = static_cast<size_t>(seed_row);
            for ( size_t nb : ga_out_adj[sr] ) dirty |= (1ULL << nb);
            for ( size_t nb : ga_in_adj[sr] ) dirty |= (1ULL << nb);
        }

        while ( dirty )
        {
            const unsigned row_idx = ctz64( dirty );
            dirty &= dirty - 1;
            bool changed = false;
            if ( !process_row( row_idx, changed ) ) return false;
            if ( changed )
            {
                for ( size_t nb : ga_out_adj[row_idx] ) dirty |= (1ULL << nb);
                for ( size_t nb : ga_in_adj[row_idx] ) dirty |= (1ULL << nb);
            }
        }
        return true;
    }

    dirty_rows.assign( pa, 0 );
    bool any_dirty = false;
    if ( seed_row < 0 )
    {
        for ( size_t r = 0; r < pa; ++r )
        {
            if ( !ga_out_adj[r].empty() || !ga_in_adj[r].empty() )
            {
                dirty_rows[r] = 1;
                any_dirty = true;
            }
        }
    }
    else
    {
        const size_t sr = static_cast<size_t>(seed_row);
        for ( size_t nb : ga_out_adj[sr] ) { dirty_rows[nb] = 1; any_dirty = true; }
        for ( size_t nb : ga_in_adj[sr] ) { dirty_rows[nb] = 1; any_dirty = true; }
    }

    while ( any_dirty )
    {
        any_dirty = false;
        for ( size_t row_idx = 0; row_idx < pa; ++row_idx )
        {
            if ( !dirty_rows[row_idx] ) continue;
            dirty_rows[row_idx] = 0;
            bool changed = false;
            if ( !process_row( row_idx, changed ) ) return false;
            if ( changed )
            {
                for ( size_t nb : ga_out_adj[row_idx] ) { dirty_rows[nb] = 1; any_dirty = true; }
                for ( size_t nb : ga_in_adj[row_idx] ) { dirty_rows[nb] = 1; any_dirty = true; }
            }
        }
    }
    return true;
}

template <bool SingleWord, typename Visitor>
bool
UllmannSGIso::next_node_visit_impl ( size_t d, Visitor & visitor, size_t & visited_count )
{
    const auto & gb_nodes = Gb_ptr->node_vector();
    const size_t matrixWords = SingleWord ? pa : (pa * nWords);
    uint64_t * snap = M_stack.data() + d * matrixWords;
    std::memcpy( snap, M_bits.data(), matrixWords * sizeof(uint64_t) );

    const bool wildcard_bond = (row_wildcard_bond[d] != 0);
    const bool check_siblings = !row_sibling_bonds[d].empty();
    const bool is_leaf = (d + 1 == pa);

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
            const bool refined = (!ga_has_edges) || refine_M_1w( static_cast<int>(d) );
            if ( refined )
            {
                cur_map[d] = node_b;
                if ( !wildcard_bond ) used_bits[0] |= (1ULL << b);

                bool keep_going = true;
                if ( !is_leaf )
                {
                    keep_going = next_node_visit_impl<true>( d + 1, visitor, visited_count );
                }
                else
                {
                    ++visited_count;
                    keep_going = visitor( cur_map.data(), pa );
                    if ( max_maps_ > 0 && visited_count >= max_maps_ )
                        keep_going = false;
                }

                cur_map[d] = nullptr;
                if ( !wildcard_bond ) used_bits[0] &= ~(1ULL << b);
                if ( !keep_going ) return false;
            }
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

                const bool refined = (!ga_has_edges) || refine_M_mw( static_cast<int>(d) );
                if ( refined )
                {
                    cur_map[d] = node_b;
                    if ( !wildcard_bond ) used_bits[w] |= (1ULL << bit);

                    bool keep_going = true;
                    if ( !is_leaf )
                    {
                        keep_going = next_node_visit_impl<false>( d + 1, visitor, visited_count );
                    }
                    else
                    {
                        ++visited_count;
                        keep_going = visitor( cur_map.data(), pa );
                        if ( max_maps_ > 0 && visited_count >= max_maps_ )
                            keep_going = false;
                    }

                    cur_map[d] = nullptr;
                    if ( !wildcard_bond ) used_bits[w] &= ~(1ULL << bit);
                    if ( !keep_going ) return false;
                }
            }
        }
    }

    return true;
}

size_t
UllmannSGIso::for_each_match ( const std::function<bool(Node * const *, size_t)> & visitor )
{
    if ( pa == 0 || pb == 0 || Gb_ptr == nullptr ) return 0;

    if ( !build_M0() ) return 0;

    build_ga_adjacency();

    const bool single_word = (nWords == 1);
    if ( ga_has_edges )
    {
        build_gb_adjacency();
        if ( single_word ? !refine_M_1w( -1 ) : !refine_M_mw( -1 ) ) return 0;
    }

    cur_map.assign( pa, nullptr );
    used_bits.assign( nWords, 0ULL );
    const size_t needed_stack = pa * pa * nWords;
    if ( M_stack.size() < needed_stack ) M_stack.resize( needed_stack );

    size_t visited_count = 0;
    if ( single_word )
        next_node_visit_impl<true>( 0, visitor, visited_count );
    else
        next_node_visit_impl<false>( 0, visitor, visited_count );
    return visited_count;
}

size_t
UllmannSGIso::find_maps ( List <Map> & maps )
{
    return for_each_match( [this, &maps]( Node * const *, size_t ) -> bool {
        maps.deposit_back( new Map( materialize_map() ) );
        return true;
    } );
}

bool
UllmannSGIso::find_first_map ( const std::function<bool(const Map&)> & accept )
{
    bool found = false;
    for_each_match( [this, &accept, &found]( Node * const *, size_t ) -> bool {
        if ( accept( materialize_map() ) )
        {
            found = true;
            return false;
        }
        return true;
    } );
    return found;
}
