/*
 * Node.cpp
 *
 *  Created on: May 11, 2010
 *      Author: justin
 */

#include "BNGcore.hpp"
#include <climits>
#include <iterator>
using namespace BNGcore;

namespace {

int compareNodeTypesStrict(const NodeType& a, const NodeType& b) {
    if (a.get_type_name() != b.get_type_name()) {
        return a.get_type_name() < b.get_type_name() ? -1 : 1;
    }
    // Distinguish molecule vs component types that share a name (for example a
    // molecule named X and a component named X on another molecule). A proper
    // subtype of ENTITY_NODE_TYPE or LINK_NODE_TYPE always has a non-null parent.
    const bool aHasParent = (!(a == ENTITY_NODE_TYPE) && a < ENTITY_NODE_TYPE) ||
                            (!(a == LINK_NODE_TYPE) && a < LINK_NODE_TYPE);
    const bool bHasParent = (!(b == ENTITY_NODE_TYPE) && b < ENTITY_NODE_TYPE) ||
                            (!(b == LINK_NODE_TYPE) && b < LINK_NODE_TYPE);
    if (aHasParent != bHasParent) {
        return aHasParent ? 1 : -1;
    }
    if (aHasParent && bHasParent) {
        const auto& aParent = a.get_parent_type().get_type_name();
        const auto& bParent = b.get_parent_type().get_type_name();
        if (aParent != bParent) {
            return aParent < bParent ? -1 : 1;
        }
    }
    return 0;
}

int compareStatesStrict(const State& a, const State& b) {
    // Use State::less (which compares exact state values without wildcard
    // matching) rather than State::operator== (where "?" matches everything
    // and breaks strict weak ordering transitivity).
    if (a.less(b)) return -1;
    if (b.less(a)) return 1;
    return 0;
}

} // namespace


//////////
// NODE //
//////////

// Constructor
Node::Node ( const NodeType & _type  )
  : type( &_type )
{
    state = type->get_state_type().get_state_object();
    index = -1;
}


// Copy Constructor
Node::Node ( const Node & orig )
  : type( orig.type )
{
    state = orig.state->clone();
    index = orig.index;
    compartment_ = orig.compartment_;
    labelTag_ = orig.labelTag_;
    explicitStateWildcard_ = orig.explicitStateWildcard_;
    requireAnyBond_ = orig.requireAnyBond_;
}


// Destructor
Node::~Node ( )
{
    delete state;
}

// set index
void
Node::set_index ( int _index )
{
    index = _index;
}


// set state
bool 
Node::set_state ( const State & new_state )
{
    // check compatible state typing!
    // Ask NodeType to do this, because some NodeTypes are more flexible than
    //  others.  For example, ChangeStateNodes may have a state of any LabelStateType.
    if ( type->check_state( new_state ) )
    {
        if ( &new_state == state )
            return true;
        State * replacement = new_state.clone();
        delete state;
        state = replacement;
        return true;
    }
    else  return false;
}


// add inbound edge method
void
Node::add_edge_in ( Node * node )
{
    return edges_in.push_back( node );   
}

// add outbound edge method
void
Node::add_edge_out ( Node * node )
{
    return edges_out.push_back( node );   
}

// remove inbound edge method
bool
Node::delete_edge_in ( Node * node )
{
    auto node_iter = std::find( edges_in.begin(), edges_in.end(), node );
    if ( node_iter == edges_in.end() )
    {   // edges from node was not found
        return false;
    }
    else
    {   // removing edge
        (*node_iter) = edges_in.back();
        edges_in.pop_back();
        return true;
    }
}

// remove outbound edge method
bool
Node::delete_edge_out ( Node * node )
{
    auto node_iter = std::find( edges_out.begin(), edges_out.end(), node );
    if ( node_iter == edges_out.end() )
    {   // edges from node was not found
        return false;
    }
    else
    {   // removing edge
        (*node_iter) = edges_out.back();
        edges_out.pop_back();
        return true;
    }
}



// find an inbound edges by node address
node_const_iter_t
Node::find_in_edge ( Node * node ) const
{
    return std::find( edges_in.begin(), edges_in.end(), node );
}
// find an inbound edges by node address
node_const_iter_t
Node::find_out_edge ( Node * node ) const
{
    return std::find( edges_out.begin(), edges_out.end(), node );
}


// node equal operator (compares type and state only).
bool
Node::operator== ( const Node & node2 ) const
{
    // check type
    if ( get_type()  != node2.get_type()  )  return false;
    // check state (wildcards allowed)
    if ( get_state() != node2.get_state() )  return false;
    // check compartment: if this node (the pattern) specifies a compartment,
    // node2 (the target species node) must be in the same compartment.
    // An empty compartment on the pattern acts as a wildcard.
    if ( !compartment_.empty() && compartment_ != node2.compartment_ )  return false;
    // check molecule-level '!+' bond wildcard: pattern molecule requires at
    // least one bound component on the matched target molecule.
    if ( requireAnyBond_ && !node2.requireAnyBond_ )
    {
        bool hasBoundComponent = false;
        for ( auto compIt = node2.edges_out_begin(); compIt != node2.edges_out_end(); ++compIt )
        {
            const Node * comp = *compIt;
            if ( comp == nullptr ) continue;
            for ( auto bondIt = comp->edges_out_begin(); bondIt != comp->edges_out_end(); ++bondIt )
            {
                const Node * bond = *bondIt;
                if ( bond != nullptr &&
                     bond->get_type() == BOND_NODE_TYPE &&
                     bond->get_state() == BOUND_STATE )
                {
                    hasBoundComponent = true;
                    break;
                }
            }
            if ( hasBoundComponent ) break;
        }
        if ( !hasBoundComponent ) return false;
    }
    // at this point the nodes are locally equivalent
    return  true;
}


// Less-than operator for canonical sorting.
// Delegates to the static less() method, comparing type, state, then index.
bool
Node::operator< ( const Node & node2 ) const
{
    return Node::less( this, &node2 );
}


// "less than" method for sorting nodes before canonical labeling.
// This function is static because sort algorithms require this prototype.
bool
Node::less ( const Node * node1, const Node * node2 )
{
    const int typeCmp = compareNodeTypesStrict( node1->get_type(), node2->get_type() );
    if ( typeCmp != 0 )
        return ( typeCmp < 0 );

    const int stateCmp = compareStatesStrict( node1->get_state(), node2->get_state() );
    if ( stateCmp != 0 )
        return ( stateCmp < 0 );

    return ( node1->index < node2->index );
}


// "less than" method for comparing nodes by index.
// This function is static because sort algorithms require this prototype.
bool
Node::less_by_index ( const Node * node1, const Node * node2 )
{
    return  (node1->index < node2->index); 
}


// get Node label (canonical)
std::string
Node::get_label ( ) const
{
    std::string s = std::to_string(index);
    s += ":";
    s += type->get_label();
    s += state->get_label();
    return s;
}





// check node typing
bool
Node::validate_typing ( bool instance ) const
{
    // define alias for *this
    const Node &      node = *this;
    const NodeType &  type = node.get_type();
    // local variables
    typemap_const_iter_t  type_iter;
    NodeType *            adj_type;
    node_const_iter_t     node_iter;
    NodeFunction *        typing_fcn;    
    int                   type_mult;
    int                   n_type;
    
    // if this is a instance of a node (rather than a pattern)
    //   check that the state not wildcard
    if ( instance )
        if ( node.get_state().is_wildcard() )  return false;
    
    // loop over child types
    for ( type_iter = type.edges_out_begin();  type_iter != type.edges_out_end();  ++type_iter )
    {
        // get type and function typing object
        adj_type   = type_iter->first;
        typing_fcn = type_iter->second;
        // reset n_type and get type multiplicity
        n_type = 0;
        type_mult = typing_fcn->map(node);
        
        // loop over children of node and find children of this type
        for ( node_iter = node.edges_out_begin();  node_iter != node.edges_out_end();  ++node_iter )
        {           
            // check type multiplcity
            if ( (*node_iter)->get_type() < *adj_type )  ++n_type;
        }
    
        // check that the number of named nodes of this type is okay. 
        if ( instance )
        {   if ( type_mult != n_type )
                return false;
        }
        else
        {   if ( type_mult < n_type  )
                return false;
        }
       
    } // done handling children
    
    
    // loop over parent types
    for ( type_iter = type.edges_in_begin();  type_iter != type.edges_in_end();  ++type_iter )
    {        
        // get type and typing function object
        adj_type   = type_iter->first;
        typing_fcn = type_iter->second;
        // reset n_type and get type multiplicity
        n_type = 0;      
        type_mult = typing_fcn->map(node);             
       
        // loop over parents of node1 and find parents of this type
        for ( node_iter = node.edges_in_begin();  node_iter != node.edges_in_end();  ++node_iter )
        {
            // check type multiplcity
            if (  (*node_iter)->get_type() < *adj_type  )  ++n_type;
        }
        
        // check that the number of named nodes of this type is okay. 
        if ( instance )
        {   if ( type_mult != n_type )
                return false;
        }
        else
        {   if ( type_mult < n_type  )
                return false;
        }
                
    } // done handling parents
    
    // overlap is ok!
    return true;
}



// write Node to BNG2 string
std::string
Node::get_BNG2_string ( link_index_t & link_index, int & next_bond ) const
{
    std::string s;

    if ( get_type() < LINK_NODE_TYPE )
    {   // handle a link node
        if ( get_state().is_wildcard() ||
             get_state().get_BNG2_string() == "!" + WILDCARD_STRING )
        {
            // A pattern's "any bond state" (!?). Must be checked BEFORE
            // get_state() == BOUND_STATE because LabelState::operator==
            // treats "?" as equal to every state.
            s += "!?";
        }
        else if ( get_state() == BOUND_STATE &&
             std::distance( edges_in_begin(), edges_in_end() ) < 2 )
        {
            // A bound link with no partner site is a pattern's "bound to
            // anything" (!+). Numbering it would write a dangling bond.
            s += "!+";
        }
        else if ( get_state() == BOUND_STATE )
        {
            // Assign bond number on first encounter (Perl convention:
            // bonds numbered in order they appear during string serialization)
            auto it = link_index.find(this);
            if ( it == link_index.end() )
            {
                link_index.insert( std::pair<const Node*,int>( this, next_bond ) );
                s += "!";
                s += std::to_string(next_bond);
                ++next_bond;
            }
            else
            {
                s += "!";
                s += std::to_string(it->second);
            }
        }
    }
    else
    {   // handle other node types.
        // local variables:
        std::string t;
        
        bool  found_entity_child;
        bool  has_entity_parent;
        Node  *child_node;
    
        std::vector<Node*>            node_order;
        std::vector<Node*>::iterator  node_iter;
        
        // add type_name
        s += get_type().get_BNG2_string( true );
        // Preserve BNGL component mapping tags (for example r%T1) when a
        // refined rule carries source-to-product correspondence labels.
        if (get_type() < ENTITY_NODE_TYPE && !get_label_tag().empty()) {
            s += "%" + get_label_tag();
        }
        // add state
        s += get_state().get_BNG2_string( );
        
        // sort out_edges using Perl BNG2 convention for components:
        // 1. By type name (lexical)
        // 2. By state label (lexical)
        // 3. By number of bound edges (descending — more bonds first)
        // 4. By already-assigned bond number (ascending — lower bond first)
        // 5. By canonical index (ascending)
        node_order = std::vector<Node*>( edges_out_begin(), edges_out_end() );
        std::sort ( node_order.begin(), node_order.end(),
            [&link_index]( const Node* a, const Node* b ) -> bool {
                // Compare type (strict weak ordering)
                const int typeCmp = compareNodeTypesStrict( a->get_type(), b->get_type() );
                if ( typeCmp != 0 )
                    return typeCmp < 0;
                // Compare state (strict weak ordering; never wildcard operator==)
                const int stateCmp = compareStatesStrict( a->get_state(), b->get_state() );
                if ( stateCmp != 0 )
                    return stateCmp < 0;
                // For entity-type children (components): sort by bond count descending
                if ( a->get_type() < ENTITY_NODE_TYPE )
                {
                    // Count bound link children and find min assigned bond number
                    int a_bonds = 0, b_bonds = 0;
                    int a_min_bond = INT_MAX, b_min_bond = INT_MAX;
                    for ( auto it = a->edges_out_begin(); it != a->edges_out_end(); ++it )
                    {
                        if ( (*it)->get_type() < LINK_NODE_TYPE &&
                             !(*it)->get_state().is_wildcard() &&
                             (*it)->get_state() == BOUND_STATE )
                        {
                            ++a_bonds;
                            auto bi = link_index.find(*it);
                            if ( bi != link_index.end() && bi->second < a_min_bond )
                                a_min_bond = bi->second;
                        }
                    }
                    for ( auto it = b->edges_out_begin(); it != b->edges_out_end(); ++it )
                    {
                        if ( (*it)->get_type() < LINK_NODE_TYPE &&
                             !(*it)->get_state().is_wildcard() &&
                             (*it)->get_state() == BOUND_STATE )
                        {
                            ++b_bonds;
                            auto bi = link_index.find(*it);
                            if ( bi != link_index.end() && bi->second < b_min_bond )
                                b_min_bond = bi->second;
                        }
                    }
                    if ( a_bonds != b_bonds )
                        return a_bonds > b_bonds;  // More bonds first (Perl convention)
                    // Tiebreaker: lower assigned bond number first
                    if ( a_min_bond != b_min_bond )
                        return a_min_bond < b_min_bond;
                }
                // Fallback to canonical index
                return a->index < b->index;
            } );
  
        // iterate over child entities
        found_entity_child = false;
        has_entity_parent = false;
        for ( node_const_iter_t parent_iter = edges_in_begin();  parent_iter != edges_in_end();  ++parent_iter )
        {
            if ( (*parent_iter)->get_type() < ENTITY_NODE_TYPE )
            {
                has_entity_parent = true;
                break;
            }
        }
        for ( node_iter = node_order.begin();  node_iter != node_order.end();  ++node_iter )
        {
            child_node = *node_iter;
            if ( child_node->get_type() < ENTITY_NODE_TYPE )
            {
                if ( found_entity_child )  t += ",";
                t += child_node->get_BNG2_string( link_index, next_bond );
                found_entity_child = true;
            }
            else if ( child_node->get_type() < LINK_NODE_TYPE )
                s += child_node->get_BNG2_string( link_index, next_bond );
        }
    
        // if there are any children, include in string
        if ( found_entity_child )
        {
            s += "(";
            s += t;
            s += ")";
        }
        else if ( !has_entity_parent )
            s += "()";

        // Per-molecule compartment suffix (@CYT) is NOT added here because it
        // changes the .net output format and breaks comparison with Perl.
        // Instead, compartment-aware dedup is handled via fingerprinting
        // in SpeciesList::add().
    }
    // return string
    return s;
}
