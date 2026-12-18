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
using namespace BNGcore;

namespace {

bool isOptionalWildcardBond(const Node* node) {
    if (node == nullptr || node->in_degree() != 1) return false;
    if (!(node->get_type() == BOND_NODE_TYPE)) return false;
    return node->get_state().get_BNG2_string() == "!?";
}

bool isSingleSiteWildcardBond(const Node* node) {
    if (node == nullptr || node->in_degree() != 1) return false;
    if (!(node->get_type() == BOND_NODE_TYPE)) return false;
    const std::string state = node->get_state().get_BNG2_string();
    return state == "!+" || state == "!?";
}

// Multiple mandatory bond nodes attached to the SAME pattern component (e.g.
// b!1!+ or b!+!+) still require distinct target bond nodes, whereas an optional
// wildcard bond (`!?`) represents zero-or-more extra bonds and may share a
// sibling bond's target when zero extra bonds are present. Wildcard bond nodes
// on DISTINCT pattern components may witness the same shared target bond.
bool siblingBondAlreadyUsesTarget(const Node* bondNode,
                                  const Node* targetBond,
                                  const Map& currentMap) {
    if (isOptionalWildcardBond(bondNode)) return false;
    for (auto ci = bondNode->edges_in_begin(); ci != bondNode->edges_in_end(); ++ci) {
        Node* parentComp = *ci;
        if (parentComp->out_degree() <= 1) continue;
        for (auto e = parentComp->edges_out_begin(); e != parentComp->edges_out_end(); ++e) {
            Node* sibling = *e;
            if (sibling == bondNode) continue;
            if (!(sibling->get_type() == BOND_NODE_TYPE)) continue;
            if (isOptionalWildcardBond(sibling)) continue;
            if (currentMap.mapf(sibling) == targetBond) return true;
        }
    }
    return false;
}

} // namespace



/////////////////
// UllmannBase //
/////////////////

// base constructor
UllmannBase::UllmannBase ( const PatternGraph & _Ga, const PatternGraph & _Gb )
  : Ga( _Ga ),
    Gb( _Gb ),
    pa( Ga.size() ),
    pb( Gb.size() ),
    M( pa )
{
    // cast constant pointer to graphs as non-constant pointer
    //  otherwise we won't be able to use the pointers later
    //  BUT, Ullmann itself shouldn't modify graphs.
    map.set_source_graph( (PatternGraph *)&Ga );
    map.set_target_graph( (PatternGraph *)&Gb );

    // Row order for the M matrix, fixed to the pattern graph's own node order.
    rowOrder.reserve(pa);
    for (node_const_iter_t row = Ga.begin(); row != Ga.end(); ++row) {
        rowOrder.push_back(*row);
    }
}



// base destructor
UllmannBase::~UllmannBase ( )
{
}



// initialize intermediate storage for M matrix objects
void
UllmannBase::initialize_M_vec ( )
{
    if ( m_vec_initialized ) return;
    M_vec.resize( pa );
    for ( size_t d = 0; d < pa; ++d )
        M_vec[d].resize( pa );
    m_vec_initialized = true;
}



// precompute dense Ga adjacency lists [0..pa-1] for O(1) lookup in refine_M
void
UllmannBase::build_ga_adjacency ( )
{
    if ( ga_adj_built ) return;
    ga_out_adj.assign( pa, {} );
    ga_in_adj.assign( pa, {} );

    // Temporarily index Ga nodes [0..pa-1], then restore (crucial when &Ga == &Gb
    // since Gb relies on its own [0..pb-1] indices for targets_mask).
    std::vector<int> saved_indices( pa );
    for ( size_t i = 0; i < pa; ++i )
    {
        saved_indices[i] = rowOrder[i]->get_index();
        rowOrder[i]->set_index( static_cast<int>(i) );
    }

    auto ga_index_of = [&]( const Node * node ) -> int {
        const int idx = node->get_index();
        if ( idx >= 0 && static_cast<size_t>(idx) < pa && rowOrder[static_cast<size_t>(idx)] == node )
            return idx;
        return -1;
    };

    for ( size_t i = 0; i < pa; ++i )
    {
        Node * node_a = rowOrder[i];
        for ( auto it = node_a->edges_out_begin(); it != node_a->edges_out_end(); ++it )
        {
            const int idx = ga_index_of( *it );
            if ( idx >= 0 )
                ga_out_adj[i].push_back( static_cast<size_t>(idx) );
        }
        for ( auto it = node_a->edges_in_begin(); it != node_a->edges_in_end(); ++it )
        {
            const int idx = ga_index_of( *it );
            if ( idx >= 0 )
                ga_in_adj[i].push_back( static_cast<size_t>(idx) );
        }
    }

    for ( size_t i = 0; i < pa; ++i )
        rowOrder[i]->set_index( saved_indices[i] );

    ga_adj_built = true;
}



// print the M matrix to cout
void
UllmannBase::print_M ( const std::vector<node_container_t> & M_mat )
{
    std::cout << std::endl << " M = " << std::endl;

    // loop over nodes in Ga
    node_const_iter_t  node_iter_b;
    for ( size_t i = 0; i < pa; ++i )
    {
        const node_container_t & row = M_mat[i];
        for ( node_iter_b = Gb.begin();  node_iter_b != Gb.end();  ++node_iter_b )
        {
            if ( std::find( row.begin(), row.end(), *node_iter_b ) != row.end() )
                std::cout << "1,";
            else
                std::cout << "0,";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}



// copy orig M onto copy
void
UllmannBase::copy_M ( const std::vector<node_container_t> & orig,
                      std::vector<node_container_t> & copy )
{
    for ( size_t i = 0; i < pa; ++i )
        copy[i] = orig[i];
}








//////////////////
// UllmannSGIso //
//////////////////

size_t
UllmannSGIso::find_maps ( List <Map> & maps )
{
    if ( rowOrder.empty() )  return 0;

    // build M0 first; bail out immediately if any pattern node has no candidates
    if ( !build_M0 ( ) )  return 0;

    // build dense Ga adjacency only once M0 is feasible
    build_ga_adjacency ( );

    // refine M
    if ( !refine_M ( ) )  return 0;

    // Assign temporary indices to Gb nodes and restore them on exit so
    // matching never clobbers canonical Nauty node indices on Gb.
    targets_mask.assign( pb, 0 );
    std::vector<int> saved_gb_indices;
    saved_gb_indices.reserve( pb );
    int gb_idx = 0;
    for ( node_const_iter_t it = Gb.begin(); it != Gb.end(); ++it, ++gb_idx ) {
        saved_gb_indices.push_back( (*it)->get_index() );
        (*it)->set_index( gb_idx );
    }
    struct RestoreGbIndices {
        const PatternGraph & graph;
        const std::vector<int> & saved;
        ~RestoreGbIndices() {
            size_t idx = 0;
            for ( node_const_iter_t it = graph.begin(); it != graph.end(); ++it, ++idx ) {
                (*it)->set_index( saved[idx] );
            }
        }
    } restore_gb{ Gb, saved_gb_indices };

    // lazily allocate M_vec stack only when search actually begins
    initialize_M_vec ( );

    // call recursive core of the subgraph isomorphism algorithm
    found_maps_ = 0;
    return next_node( 0, maps );
}

bool
UllmannSGIso::find_first_map ( const std::function<bool(const Map&)> & accept )
{
    if ( rowOrder.empty() )  return false;
    if ( !build_M0 ( ) )  return false;
    build_ga_adjacency ( );
    if ( !refine_M ( ) )  return false;

    targets_mask.assign( pb, 0 );
    std::vector<int> saved_gb_indices;
    saved_gb_indices.reserve( pb );
    int gb_idx = 0;
    for ( node_const_iter_t it = Gb.begin(); it != Gb.end(); ++it, ++gb_idx ) {
        saved_gb_indices.push_back( (*it)->get_index() );
        (*it)->set_index( gb_idx );
    }
    struct RestoreGbIndices {
        const PatternGraph & graph;
        const std::vector<int> & saved;
        ~RestoreGbIndices() {
            size_t idx = 0;
            for ( node_const_iter_t it = graph.begin(); it != graph.end(); ++it, ++idx ) {
                (*it)->set_index( saved[idx] );
            }
        }
    } restore_gb{ Gb, saved_gb_indices };

    initialize_M_vec ( );
    return next_node_first( 0, accept );
}



// core recursive algorithm
size_t
UllmannSGIso::next_node ( size_t d, List <Map> & maps )
{
    size_t num_sg_iso = 0;
    Node *node_a = rowOrder[d];

    // put a pristine copy of M at M_vec[d];
    copy_M( M, M_vec[d] );

    // look for next way to map node Ga_d into graph Gb
    node_container_t & possible_matches = M[d];
    col_iter_t  col_iter = possible_matches.begin();
    const bool wildcard_bond = isSingleSiteWildcardBond(node_a);
    const bool is_bond = wildcard_bond || (node_a->get_type() == BOND_NODE_TYPE);

    while ( wildcard_bond ? (col_iter != possible_matches.end())
                          : find_next_match( col_iter, possible_matches.end() ) )
    {
        // get match node_b first (before we screw with possible_matches set)
        Node *node_b = *col_iter;
        if ( is_bond && siblingBondAlreadyUsesTarget(node_a, node_b, map) )
        {
            ++col_iter;
            continue;
        }

        // Where node_b sits in this row. copy_M restores the row to exactly the
        // contents it had on entry to this level, so the slot is still valid
        // after the restore and the iterator can be recovered by offset rather
        // than by searching the restored row for node_b again.
        size_t  node_b_index = col_iter - possible_matches.begin();
        // true when this was the last candidate, i.e. the loop is about to exit
        bool  last_candidate = ( node_b_index + 1 == possible_matches.size() );

        // delete possible matches, except for col_node
        //  NOTE: this will be restored later when we call copy_M
        possible_matches.clear();
        possible_matches.push_back( node_b );

        // refine M and continue, if possible
        if ( refine_M() )
        {
            // extend subgraph isomorphism map
            map.insert( node_a, node_b );
            // flag col_node as mapped (skip injectivity mask for single-site
            // wildcard bond predicates so distinct sites may witness the same
            // target bond)
            if ( !wildcard_bond )
            {
                targets.push_back( node_b );
                targets_mask[node_b->get_index()] = 1;
            }

            if ( d+1 < pa )
            {   // goto next row_node
                num_sg_iso += next_node( d+1, maps );
            }
            else
            {   // we have a subgraph isomorphism!!
                maps.push_back( map );
                ++num_sg_iso;
                ++found_maps_;
            }

            // remove map of row_node
            map.erase( node_a );
            // free up col_node
            if ( !wildcard_bond )
            {
                targets.pop_back();
                targets_mask[node_b->get_index()] = 0;
            }
            if ( max_maps_ > 0 && found_maps_ >= max_maps_ )
            {
                break;
            }
        }
        // Advance to the next candidate. Restoring M is only worth doing when
        // there is another candidate to try: on the last one the caller
        // overwrites M wholesale from its own snapshot before reading it again,
        // so that restore is dead work.
        if ( last_candidate )  break;
        copy_M( M_vec[d], M );

        col_iter = possible_matches.begin() + node_b_index + 1;
    }

    return num_sg_iso;
}

bool
UllmannSGIso::next_node_first ( size_t d, const std::function<bool(const Map&)> & accept )
{
    Node *node_a = rowOrder[d];
    copy_M( M, M_vec[d] );

    node_container_t & possible_matches = M[d];
    col_iter_t col_iter = possible_matches.begin();
    const bool wildcard_bond = isSingleSiteWildcardBond(node_a);
    const bool is_bond = wildcard_bond || (node_a->get_type() == BOND_NODE_TYPE);

    while ( wildcard_bond ? (col_iter != possible_matches.end())
                          : find_next_match( col_iter, possible_matches.end() ) )
    {
        Node *node_b = *col_iter;
        if ( is_bond && siblingBondAlreadyUsesTarget(node_a, node_b, map) )
        {
            ++col_iter;
            continue;
        }

        size_t node_b_index = col_iter - possible_matches.begin();
        bool last_candidate = ( node_b_index + 1 == possible_matches.size() );

        possible_matches.clear();
        possible_matches.push_back( node_b );

        bool found = false;
        if ( refine_M() )
        {
            map.insert( node_a, node_b );
            if ( !wildcard_bond )
            {
                targets.push_back( node_b );
                targets_mask[node_b->get_index()] = 1;
            }

            if ( d + 1 < pa )
            {
                found = next_node_first( d + 1, accept );
            }
            else
            {
                found = accept( map );
            }

            map.erase( node_a );
            if ( !wildcard_bond )
            {
                targets.pop_back();
                targets_mask[node_b->get_index()] = 0;
            }
        }
        if ( found )  return true;
        if ( last_candidate )  break;
        copy_M( M_vec[d], M );
        col_iter = possible_matches.begin() + node_b_index + 1;
    }

    return false;
}





bool
UllmannSGIso::find_next_match ( col_iter_t & col_iter, const col_iter_t & col_end )
{
    while (  col_iter != col_end  )
    {
        // see if match node is already occupied
        if ( !targets_mask[(*col_iter)->get_index()] )
            return true;

        // if occupied, look for next possible match
        ++col_iter;
    }
    return false;
}



// build Ullman's M0 matrix (load into member M)
bool
UllmannSGIso::build_M0 ( )
{
    //   m_ij = 1   if and only if:
    //     (1)   ga_i == gb_j (type/state compatibility check)
    //     (2)   in_degree(ga_i) <= in_degree(gb_j)
    //     (3)   out_degree(ga_i) <= out_degree(gb_j)

    node_const_iter_t  node_iter_b;
    Node         *node_a, *node_b;
    size_t       in_deg_a, out_deg_a;

    // Every candidate test opens with a NodeType comparison, and that
    // comparison walks the type-name strings. Within one row the same target
    // NodeType comes up again and again, and comparing a given NodeType object
    // against this row's Node always yields the same verdict, so record the
    // verdict the first time an object is seen and reuse it after that. The
    // row is still filled in Gb iteration order, so the candidate lists this
    // produces are identical to the uncached ones - only the repeated string
    // comparisons go away.
    std::vector < std::pair < const NodeType *, bool> >  type_verdict;

    // Evaluate more selective pattern rows first (non-wildcard components and
    // bond nodes before molecules) so infeasible (pattern, target) pairs bail
    // out immediately. Results are still written to M[row_idx] in exact Gb
    // order, so M is identical whenever build_M0 succeeds.
    std::vector<size_t> evalOrder;
    evalOrder.reserve(pa);
    for ( size_t i = 0; i < pa; ++i ) {
        const Node* na = rowOrder[i];
        if ( na->in_degree() > 0 && !na->get_state().is_wildcard() )
            evalOrder.push_back(i);
    }
    for ( size_t i = 0; i < pa; ++i ) {
        const Node* na = rowOrder[i];
        if ( !(na->in_degree() > 0 && !na->get_state().is_wildcard()) )
            evalOrder.push_back(i);
    }

    // loop over nodes in G_alpha in selective order
    for ( size_t idx_pos = 0; idx_pos < pa; ++idx_pos )
    {
        const size_t i = evalOrder[idx_pos];
        node_a = rowOrder[i];
        in_deg_a  = node_a->in_degree();
        out_deg_a = node_a->out_degree();
        size_t required_out_deg_a = out_deg_a;
        if ( out_deg_a > 1 ) {
            size_t optional_wildcards = 0;
            for ( auto e = node_a->edges_out_begin(); e != node_a->edges_out_end(); ++e ) {
                if ( isOptionalWildcardBond(*e) ) ++optional_wildcards;
            }
            if ( optional_wildcards > 0 ) {
                required_out_deg_a = (out_deg_a > optional_wildcards)
                    ? (out_deg_a - optional_wildcards)
                    : 1;
            }
        }

        node_container_t & possible_match_nodes = M[i];
        possible_match_nodes.clear();
        const NodeType * type_a = &node_a->get_type();

        // loop over nodes in G_beta
        type_verdict.clear();
        for ( node_iter_b = Gb.begin(); node_iter_b != Gb.end(); ++node_iter_b )
        {
            node_b = *node_iter_b;
            // check degree - cheapest of the three tests, so it goes first
            if (  !(in_deg_a <= node_b->in_degree())  ||  !(required_out_deg_a <= node_b->out_degree())  )
                continue;

            // see if the types match: fast pointer equality first, then per-row cache
            const NodeType * type_b = &node_b->get_type();
            bool type_equal = false;
            if ( type_b == type_a )
            {
                type_equal = true;
            }
            else
            {
                bool type_seen = false;
                for ( auto v = type_verdict.begin(); v != type_verdict.end(); ++v )
                {
                    if ( v->first == type_b )  { type_equal = v->second;  type_seen = true;  break; }
                }
                if ( !type_seen )
                {
                    type_equal = ( *type_a == *type_b );
                    type_verdict.push_back ( std::make_pair ( type_b, type_equal ) );
                }
            }
            if ( !type_equal )  continue;

            if (  node_a->matches_without_type_check( *node_b )  )
                // add node_b as a possible match to node_a
                possible_match_nodes.push_back(node_b);
        }

        // If any pattern node has zero compatible targets, no isomorphism exists.
        if ( possible_match_nodes.empty() )
            return false;
    }
    return true;
}



// refine the M matrix
bool
UllmannSGIso::refine_M ( )
{
    // refine M until converged
    bool converged = false;
    while ( !converged )
    {
        // assume converged until we find a bad m_ij
        converged = true;

        // loop over nodes in Ga (i.e. rows of M)
        for ( size_t row_idx = 0; row_idx < pa; ++row_idx )
        {
            // loop over possible matches in Gb and compact in-place (preserving order)
            node_container_t & possible_matches = M[row_idx];
            const size_t n = possible_matches.size();
            size_t write_idx = 0;
            for ( size_t read_idx = 0; read_idx < n; ++read_idx )
            {
                Node * candidate = possible_matches[read_idx];
                if ( refine_M( row_idx, candidate ) )
                {
                    possible_matches[write_idx++] = candidate;
                }
            }
            if ( write_idx == 0 )
                return false;
            if ( write_idx != n )
            {
                possible_matches.resize( write_idx );
                converged = false;
            }
        }
    }
    return true;
}



// determine if node_a matched to node_b is valid
bool
UllmannSGIso::refine_M ( size_t row_idx, Node * node_b )
{
    // loop over nodes adjacent to node_a via OUT-edges
    const auto & out_neighbors = ga_out_adj[row_idx];
    for ( size_t adj_idx : out_neighbors )
    {
        const node_container_t & possible_adj_a_matches = M[adj_idx];
        bool a_match_b = false;
        for ( Node * m : possible_adj_a_matches )
        {
            if ( node_b->find_out_edge( m ) != node_b->edges_out_end() )
            {
                a_match_b = true;
                break;
            }
        }
        if ( !a_match_b )
            return false;
    }

    // Also check IN-edges: for each in-neighbor of node_a, there must be a
    // corresponding in-neighbor of node_b among the possible matches.
    const auto & in_neighbors = ga_in_adj[row_idx];
    for ( size_t adj_idx : in_neighbors )
    {
        const node_container_t & possible_adj_a_matches = M[adj_idx];
        bool a_match_b = false;
        for ( Node * m : possible_adj_a_matches )
        {
            if ( node_b->find_in_edge( m ) != node_b->edges_in_end() )
            {
                a_match_b = true;
                break;
            }
        }
        if ( !a_match_b )
            return false;
    }
    return true;
}
