#ifndef BNGCORE_ULLMANN_HPP_
#define BNGCORE_ULLMANN_HPP_

#include <cstdint>
#include <functional>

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
            UllmannBase  ( const PatternGraph & _Ga, const PatternGraph & _Gb  );
            virtual ~UllmannBase ( );
          
            virtual size_t  find_mappings ( List <Map> & maps ) { return 0; };

        protected:
            void  build_ga_adjacency ( );

            // Ga is the subgraph, Gb is the graph
            const PatternGraph &  Ga;
            const PatternGraph &  Gb;
            // number of nodes in each graph
            const size_t   pa;
            const size_t   pb;
            const size_t   nWords;
            // flat bitset permutation matrix M: pa * nWords uint64_t words
            std::vector< uint64_t >              M_bits;
            // flat backtracking snapshot stack: pa * pa * nWords words (lazy)
            std::vector< uint64_t >              M_stack;
            // precomputed Gb node table and adjacency bitsets (built once M0 succeeds)
            std::vector< Node * >                gb_nodes;
            std::vector< uint64_t >              gb_out_bits;
            std::vector< uint64_t >              gb_in_bits;
            // precomputed Ga adjacency in dense row indices [0..pa-1]
            std::vector< std::vector< size_t > > ga_out_adj;
            std::vector< std::vector< size_t > > ga_in_adj;
            // precomputed per-row bond predicates and mandatory sibling bond rows
            std::vector< uint8_t >               row_wildcard_bond;
            std::vector< std::vector< size_t > > row_sibling_bonds;
            bool                                 ga_adj_built = false;
            // current partial assignment (row i -> Node* in Gb, nullptr if unassigned)
            std::vector< Node * >                cur_map;
            // bitset of occupied target nodes in Gb (size nWords)
            std::vector< uint64_t >              used_bits;

            // Deterministic row order for the M matrix.
            //
            // `rowOrder` holds the rows in `Ga` iteration order (insertion
            // order), independent of heap addresses / ASLR, so the order in
            // which pattern nodes are assigned and subgraph isomorphisms are
            // emitted is stable across processes and runs.
            std::vector <Node*>  rowOrder;
    };

    //////////////////
    // UllmannSGIso //
    //////////////////

    // Subgraph Isomorphism using Ullmann's 1976 method (bit-parallel refinement)
    class UllmannSGIso : public UllmannBase
    {
        public:
            // structors
            UllmannSGIso  ( const PatternGraph & Ga, const PatternGraph & Gb  ) : UllmannBase ( Ga, Gb ) {};
            virtual ~UllmannSGIso ( ) {};

            // find subgraph isomorphisms
            virtual size_t  find_maps ( List <Map> & maps );
            // Find the first subgraph isomorphism accepted by `accept`.
            // Stops immediately once `accept` returns true.
            bool find_first_map ( const std::function<bool(const Map&)> & accept );
            // Set maximum number of maps to find (0 = unlimited). Stops early once limit reached.
            void set_max_maps ( size_t max ) { max_maps_ = max; };

        protected:
            bool     build_M0  ( );
            void     build_gb_adjacency ( );
            bool     refine_M_1w ( );
            bool     refine_M_mw ( );
            bool     sibling_bond_uses_target ( size_t row_idx, const Node * target ) const;
            Map      materialize_map ( ) const;
            template <bool SingleWord>
            size_t   next_node_impl ( size_t d, List <Map> & sg_iso_maps );
            template <bool SingleWord>
            bool     next_node_first_impl ( size_t d, const std::function<bool(const Map&)> & accept );
            size_t   max_maps_ = 0;  // 0 = unlimited
            size_t   found_maps_ = 0;
    };   
   

}


#endif /* BNGCORE_ULLMANN_HPP_ */
