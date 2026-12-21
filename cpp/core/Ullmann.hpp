#ifndef BNGCORE_ULLMANN_HPP_
#define BNGCORE_ULLMANN_HPP_

#include <cstdint>
#include <functional>
#include <utility>
#include <vector>

#include "BNGcore.hpp"

namespace BNGcore
{

    /////////////////
    // UllmannBase //
    /////////////////
    
    class UllmannBase
    {   
        public:
            // structors
            explicit UllmannBase ( const PatternGraph & _Ga );
            UllmannBase  ( const PatternGraph & _Ga, const PatternGraph & _Gb );
            virtual ~UllmannBase ( );
          
            virtual size_t  find_mappings ( List <Map> & ) { return 0; };

            const node_container_t & pattern_nodes ( ) const { return rowOrder; }

        protected:
            void  build_ga_metadata ( );
            void  build_ga_adjacency ( );

            // Ga is the subgraph, Gb is the target graph (may be reset across calls)
            const PatternGraph &  Ga;
            const PatternGraph *  Gb_ptr = nullptr;
            // number of nodes in each graph
            const size_t   pa;
            size_t         pb = 0;
            size_t         nWords = 0;

            // Deterministic row order for the M matrix: direct reference to Ga's
            // node vector (insertion order, independent of heap addresses / ASLR).
            const node_container_t & rowOrder;

            // Precomputed Ga row metadata (computed once per pattern, reused across targets)
            std::vector< size_t >                row_in_deg;
            std::vector< size_t >                row_req_out_deg;
            std::vector< const NodeType * >      row_type;
            std::vector< uint64_t >              row_type_hash;
            std::vector< const StateType * >     row_state_type;
            std::vector< const LabelState * >    row_label_state;
            // 0 = general, 1 = trivial (NullState/wildcard, no comp/anyBond), 2 = concrete LabelState
            std::vector< uint8_t >               row_match_kind;
            std::vector< size_t >                row_eval_order;
            bool                                 ga_meta_built = false;

            // Precomputed Ga adjacency in dense row indices [0..pa-1]
            std::vector< std::vector< size_t > > ga_out_adj;
            std::vector< std::vector< size_t > > ga_in_adj;
            // Precomputed per-row bond predicates and mandatory sibling bond rows
            std::vector< uint8_t >               row_wildcard_bond;
            std::vector< std::vector< size_t > > row_sibling_bonds;
            bool                                 ga_adj_built = false;
            bool                                 ga_has_edges = false;

            // Reusable working buffers across reset_target() calls
            std::vector< uint64_t >              M_bits;
            std::vector< uint64_t >              M_stack;
            std::vector< uint64_t >              active_b_words;
            std::vector< uint64_t >              gb_out_bits;
            std::vector< uint64_t >              gb_in_bits;
            std::vector< Node * >                cur_map;
            std::vector< uint64_t >              used_bits;
            std::vector< uint8_t >               dirty_rows;
    };

    //////////////////
    // UllmannSGIso //
    //////////////////

    // Subgraph Isomorphism using Ullmann's 1976 method (bit-parallel refinement)
    class UllmannSGIso : public UllmannBase
    {
        public:
            // structors
            explicit UllmannSGIso ( const PatternGraph & Ga ) : UllmannBase ( Ga ) {};
            UllmannSGIso  ( const PatternGraph & Ga, const PatternGraph & Gb ) : UllmannBase ( Ga, Gb ) {};
            virtual ~UllmannSGIso ( ) {};

            // Reuse this matcher (and its precomputed Ga metadata/adjacency and
            // working buffers) on a new target graph Gb. Clears node constraints.
            void reset_target ( const PatternGraph & newGb );

            // Constrain `pattern_node` (in Ga) to map only to `target_node` (in Gb).
            // Cleared automatically by reset_target() or clear_constraints().
            void constrain_node ( const Node * pattern_node, const Node * target_node );
            void clear_constraints ( ) { constraints_.clear(); };

            // find subgraph isomorphisms
            virtual size_t  find_maps ( List <Map> & maps );
            // Find the first subgraph isomorphism accepted by `accept`.
            // Stops immediately once `accept` returns true.
            bool find_first_map ( const std::function<bool(const Map&)> & accept );

            // Zero-Map-allocation visitor: invokes `visitor(cur_map, pa)` where
            // `cur_map[i]` is the target Node* matched to `pattern_nodes()[i]`.
            // Returning false from `visitor` stops the search immediately.
            // Returns the number of matches visited.
            size_t for_each_match ( const std::function<bool(Node * const *, size_t)> & visitor );

            // Materialize the current match (valid inside a `for_each_match` callback).
            Map materialize_map ( ) const;

            // Set maximum number of maps to find (0 = unlimited). Stops early once limit reached.
            void set_max_maps ( size_t max ) { max_maps_ = max; };

        protected:
            bool     build_M0  ( );
            void     build_gb_adjacency ( );
            bool     refine_M_1w ( int seed_row );
            bool     refine_M_mw ( int seed_row );
            bool     sibling_bond_uses_target ( size_t row_idx, const Node * target ) const;
            template <bool SingleWord, typename Visitor>
            bool     next_node_visit_impl ( size_t d, Visitor & visitor, size_t & visited_count );

            std::vector< std::pair<size_t, const Node *> > constraints_;
            size_t   max_maps_ = 0;  // 0 = unlimited
    };   
   

}


#endif /* BNGCORE_ULLMANN_HPP_ */
