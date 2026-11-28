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
    M_vec( pa, ullmann_M_t() ),
    targets_mask( pb, false )
 {
     // cast constant pointer to graphs as non-constant pointer
     //  otherwise we won't be able to use the pointers later
     //  BUT, Ullmann itself shouldn't modify graphs.    
     map.set_source_graph( (PatternGraph *)&Ga );
     map.set_target_graph( (PatternGraph *)&Gb );
 
     // Assign temporary indices to Gb nodes for fast bitset access
     node_const_iter_t it;
     int i = 0;
     for (it = Gb.begin(); it != Gb.end(); ++it, ++i) {
         (*it)->set_index(i);
     }

    // Row order for the M matrix, fixed to the pattern graph's own node order.
    // See UllmannBase::rowOrder for why address order cannot be used here.
    for (node_const_iter_t row = Ga.begin(); row != Ga.end(); ++row) {
        rowOrder.push_back(*row);
    }
 }



// base destructor
UllmannBase::~UllmannBase ( )
{
    row_iter_t row_iter;
    std::vector < ullmann_M_t >::iterator  M_vec_iter;    
    
    // clear M
    for ( row_iter_t row_iter = M.begin();  row_iter != M.end();  ++row_iter )
        delete row_iter->second;
    M.clear();
        
    // clear M_vec
    for ( M_vec_iter = M_vec.begin();  M_vec_iter != M_vec.end();  ++M_vec_iter )
    {
        // loop over maps
        for ( row_iter = M_vec_iter->begin();  row_iter != M_vec_iter->end();  ++row_iter )
            delete row_iter->second;
    }
    M_vec.clear();
}



// initialize intermediate storage for M matrix objects
void
UllmannBase::initialize_M_vec ( )
{
    node_const_iter_t  node_iter;
    std::vector < ullmann_M_t >::iterator  M_vec_iter;

    // iterator over elements of Mvec
    for ( M_vec_iter = M_vec.begin();  M_vec_iter != M_vec.end();  ++M_vec_iter )
    {
        // loop over nodes in G_alpha
        for ( node_iter = Ga.begin(); node_iter != Ga.end(); ++node_iter )
            (*M_vec_iter).insert ( std::pair <Node*, node_container_t*> (*node_iter, new node_container_t) );
    }    
}



// print the M matrix to cout
void
UllmannBase::print_M ( ullmann_M_t & M )
{
    std::cout << std::endl << " M = " << std::endl;;
    
    // loop over nodes in Ga
    row_iter_t   row_iter_m1;
    col_iter_t   col_end, col_iter_m1;
    node_const_iter_t  node_iter_a, node_iter_b;
    for ( node_iter_a = Ga.begin();  node_iter_a != Ga.end();  ++node_iter_a )
    {
        // set row iter to Ith row of M
        row_iter_m1 = M.find( *node_iter_a );        
        // get iter to last element in column of Ith row
        col_end = row_iter_m1->second->end();
        
        // loop over nodes in Gb
        for ( node_iter_b = Gb.begin();  node_iter_b != Gb.end();  ++node_iter_b )
        {
            // see if M_ij=1
            col_iter_m1 = std::find( row_iter_m1->second->begin(), row_iter_m1->second->end(), *node_iter_b );
            //col_iter_m1 = row_iter_m1->second->find( *node_iter_b );
            if ( col_iter_m1 != col_end )
                std::cout << "1,";
            else
                std::cout << "0,";
        }
        std::cout << std::endl;
    }
    std::cout << std::endl;
}



// copy orig M onto ullmann_M_t structure reference given by copy
void
UllmannBase::copy_M ( ullmann_M_t & orig, ullmann_M_t & copy )
{
    // IMPORTANT: assumes the row keys are the same in orig and copy, so
    // we can just iterate through both simultaneously

    // Copy contents from original.
    row_iter_t  row_iter1 = orig.begin();
    row_iter_t  row_iter2 = copy.begin();
    while (  row_iter1 != orig.end()  )
    {   
        *(row_iter2->second) = *(row_iter1->second);
        ++row_iter1;  ++row_iter2;
    }
}









//////////////////
// UllmannSGIso //
//////////////////

size_t
UllmannSGIso::find_maps ( List <Map> & maps )
{    
    bool return_val;
    
    // initialize M_vec
    initialize_M_vec ( );
    
    // build M0
    return_val = build_M0 ( );        
    
    // debug
    //std::cout << "construct M0: " << std::endl;
    //print_M();
                       
    // refine M
    return_val = refine_M ( );
    if ( !return_val )  return 0;
    
    // debug
    //std::cout << "first refinement results: " << std::endl;
    //print_M();
    
    // An empty pattern graph has no rows to walk. Guarding here also avoids
    // dereferencing the end iterator, which the previous M.begin() seed would
    // have done in this case.
    if ( rowOrder.empty() )  return 0;

    // call recursive core of the subgraph isomorphism algorithm
    return next_node( 0, maps );
}



// core recursive algorithm
size_t
UllmannSGIso::next_node ( size_t d, List <Map> & maps )
{
    size_t num_sg_iso = 0;
    // Row `d` in pattern-graph order, looked up by key rather than reached by
    // stepping a std::map iterator. That lookup is the fix: it makes the order
    // in which pattern nodes are assigned - and hence the order embeddings are
    // emitted - independent of node addresses. See UllmannBase::rowOrder.
    row_iter_t row_iter = M.find( rowOrder[d] );
    Node *node_a = row_iter->first;

    // note: first index of vectors is 0, rather than 1.
    //std::cout << "next_node, level: " << d << std::endl;
 
    // put a pristine copy of M at M_vec[d];
    //push_M();
    copy_M( M, M_vec[d] );
    
    // look for next way to map node Ga_d into graph Gb
    node_container_t  *possible_matches = row_iter->second;
    col_iter_t  col_iter = possible_matches->begin();
    const bool wildcard_bond = isSingleSiteWildcardBond(node_a);
    const bool is_bond = wildcard_bond || (node_a->get_type() == BOND_NODE_TYPE);
    
    // debug
    //if ( d == 4 ) print_M();
    
    while ( wildcard_bond ? (col_iter != possible_matches->end())
                          : find_next_match( col_iter, possible_matches->end() ) )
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
        size_t  node_b_index = col_iter - possible_matches->begin();
        // true when this was the last candidate, i.e. the loop is about to exit
        bool  last_candidate = ( node_b_index + 1 == possible_matches->size() );
    
        // delete possible matches, except for col_node
        //  NOTE: this will be restored later when we call copy_M
        possible_matches->clear();
        //possible_matches->insert( node_b );
        possible_matches->push_back( node_b );
        
        // refine M and continue, if possible
        if ( refine_M() )
        {
            // debug
            //if ( d==4 ) print_M(); 
         
            // extend subgraph isomorphism map
            map.insert( node_a, node_b );
            // flag col_node as mapped (skip injectivity mask for single-site
            // wildcard bond predicates so distinct sites may witness the same
            // target bond)
            if ( !wildcard_bond )
            {
                targets.push_back( node_b );
                targets_mask[node_b->get_index()] = true;
            }
        
            if ( d+1 < pa )
            {   // goto next row_node
                // Each level resolves its own row from rowOrder, so there is
                // no iterator to advance or rewind here any more.
                num_sg_iso += next_node( d+1, maps );
            }
            else
            {   // we have a subgraph isomorphism!!
                maps.push_back( map );
                ++num_sg_iso;
            }   
      
            // remove map of row_node
            map.erase( node_a );
            // free up col_node
            if ( !wildcard_bond )
            {
                targets.pop_back();
                targets_mask[node_b->get_index()] = false;
            }
        }
        // Advance to the next candidate. Restoring M is only worth doing when
        // there is another candidate to try: on the last one the caller
        // overwrites M wholesale from its own snapshot before reading it again,
        // so that restore is dead work.
        if ( last_candidate )  break;
        copy_M( M_vec[d], M );

        col_iter = possible_matches->begin() + node_b_index + 1;

    }
    
    //debug
    //std::cout << "return from level " << d << std::endl;
    
    // remove stored M from the stack
    //pop_M( );
    
    return num_sg_iso;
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
    
    node_const_iter_t  node_iter_a, node_iter_b;
    Node         *node_a, *node_b;
    size_t       in_deg_a, out_deg_a;
    col_iter_t   col_iter;

    // Every candidate test opens with a NodeType comparison, and that
    // comparison walks the type-name strings. Within one row the same target
    // NodeType comes up again and again, and comparing a given NodeType object
    // against this row's Node always yields the same verdict, so record the
    // verdict the first time an object is seen and reuse it after that. The
    // row is still filled in Gb iteration order, so the candidate lists this
    // produces are identical to the uncached ones - only the repeated string
    // comparisons go away.
    std::vector < std::pair < const NodeType *, bool> >  type_verdict;
    
    // loop over nodes in G_alpha
    for ( node_iter_a = Ga.begin(); node_iter_a != Ga.end(); ++node_iter_a )
    {
        node_a = *node_iter_a;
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
        
        // Reuse or allocate container for row node_a
        node_container_t * possible_match_nodes;
        row_iter_t row_finder = M.find(node_a);
        if (row_finder == M.end()) {
            possible_match_nodes = new node_container_t;
            M.insert ( std::pair <Node*, node_container_t*> (node_a, possible_match_nodes) );
        } else {
            possible_match_nodes = row_finder->second;
            possible_match_nodes->clear();
        }
           
        // loop over nodes in G_beta
        type_verdict.clear();
        for ( node_iter_b = Gb.begin(); node_iter_b != Gb.end(); ++node_iter_b )
        {
            node_b = *node_iter_b;
            // check degree - cheapest of the three tests, so it goes first
            if (  !(in_deg_a <= node_b->in_degree())  ||  !(required_out_deg_a <= node_b->out_degree())  )
                continue;

            // see if the types match, reusing this row's earlier verdict for
            //  this same type object where we have one
            const NodeType * type_b = &node_b->get_type();
            bool type_equal = false;
            bool type_seen = false;
            for ( std::vector < std::pair < const NodeType *, bool> >::iterator
                    v = type_verdict.begin(); v != type_verdict.end(); ++v )
            {
                if ( v->first == type_b )  { type_equal = v->second;  type_seen = true;  break; }
            }
            if ( !type_seen )
            {
                type_equal = ( node_a->get_type() == *type_b );
                type_verdict.push_back ( std::make_pair ( type_b, type_equal ) );
            }
            if ( !type_equal )  continue;

            if (  *node_a == *node_b  )
                // add node_b as a possible match to node_a
                possible_match_nodes->push_back(node_b);
        }
    }
    return true;
}



// refine the M matrix
bool
UllmannSGIso::refine_M ( )
{
    //std::cout << "refine_M: " << std::endl;

    // declare some local iterators (be safe)
    row_iter_t        row_iter, row_end;
    col_iter_t        col_iter, col_end, col_next;
    node_container_t  possible_matches;

    // refine M until converged
    bool converged = false;
    while ( !converged )
    {
        // assume converged until we find a bad m_ij
        converged = true;
        
        // loop over nodes in Ga (i.e. rows of M)
        row_end  = M.end();
        for ( row_iter = M.begin();  row_iter != row_end;  ++row_iter  )
        {
            // loop over possible matches in Gb
            node_container_t * possible_matches = row_iter->second;
            col_iter = possible_matches->begin();
            while ( col_iter != possible_matches->end() )
            {
                // refine M for each possible match
                if ( !refine_M( row_iter, col_iter ) )
                {
                    // this match is no good — erase returns valid iterator to next element
                    col_iter = possible_matches->erase( col_iter );

                    //  check if this search branch is futile
                    if (  possible_matches->size() == 0  )
                        return false;

                    converged = false;
                }
                else
                    ++col_iter;
            }
        }
    }
    return true;
}



// determine if node_a matched to node_b is valid
bool
UllmannSGIso::refine_M ( row_iter_t & row_iter, col_iter_t & col_iter )
//Ullmann::refine_M ( Node * node_a , Node * node_b  )
{
    // get nodes
    Node * node_a = row_iter->first;
    Node * node_b = *col_iter;

    // declare some iterators
    node_const_iter_t  adj_a_iter, adj_a_end;
    node_iter_t  matches_iter, matches_end;
    node_container_t  *possible_adj_a_matches;
    
    // ends up false if a cannot match b
    bool  a_match_b;    
    
    // loop over nodes adjacent to node_a via OUT-edges
    adj_a_end = node_a->edges_out_end();
    for ( adj_a_iter = node_a->edges_out_begin();  adj_a_iter != adj_a_end;  ++adj_a_iter )
    {
        // get set of possible matches to adj_a
        possible_adj_a_matches = M.find( *adj_a_iter )->second;
        // only change to true if we find a possible match to adj_a that is adjacent to node_b
        a_match_b = false;
        // loop over possible matches of adj_a
        matches_end = possible_adj_a_matches->end();
        for ( matches_iter = possible_adj_a_matches->begin();
                matches_iter != matches_end;  ++matches_iter  )
        {
            // see if there is an edge from  node_b to match
            if (  node_b->find_out_edge( *matches_iter )  !=  node_b->edges_out_end()  )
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
    // This is essential for nodes with zero out-degree (e.g., bond nodes)
    // and for full graph isomorphism of undirected graphs stored as directed edges.
    adj_a_end = node_a->edges_in_end();
    for ( adj_a_iter = node_a->edges_in_begin();  adj_a_iter != adj_a_end;  ++adj_a_iter )
    {
        row_iter_t adj_row = M.find( *adj_a_iter );
        if ( adj_row == M.end() )
            continue;  // in-neighbor not in pattern (subgraph matching) — skip
        possible_adj_a_matches = adj_row->second;
        a_match_b = false;
        matches_end = possible_adj_a_matches->end();
        for ( matches_iter = possible_adj_a_matches->begin();
                matches_iter != matches_end;  ++matches_iter  )
        {
            if (  node_b->find_in_edge( *matches_iter )  !=  node_b->edges_in_end()  )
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



