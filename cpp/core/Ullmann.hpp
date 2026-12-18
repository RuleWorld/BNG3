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
            void  initialize_M_vec ( );
            void  build_ga_adjacency ( );
            void  copy_M ( const std::vector<node_container_t> & orig,
                           std::vector<node_container_t> & copy );

            void  print_M ( const std::vector<node_container_t> & M );

            // Ga is the subgraph, Gb is the graph
            const PatternGraph &  Ga;
            const PatternGraph &  Gb;            
            // number of nodes in each graph
            const size_t   pa;
            const size_t   pb;
            // permutation matrix M: flat vector of pa rows indexed by Ga order
            std::vector< node_container_t >                  M;
            // stack of intermediate permutation matrices (allocated lazily)
            std::vector< std::vector< node_container_t > >   M_vec;
            // precomputed Ga adjacency in dense row indices [0..pa-1]
            std::vector< std::vector< size_t > >             ga_out_adj;
            std::vector< std::vector< size_t > >             ga_in_adj;
            bool                                             ga_adj_built = false;
            bool                                             m_vec_initialized = false;
            // tracking structures (F=targets, H=maps are defined in Ullmann 1976)
            node_container_t      targets;
            std::vector<uint8_t>  targets_mask;
            Map                   map;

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
    
    // Subgraph Isomorphism using Ullmann's 1976 method (basically)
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
            // Depth is an index into UllmannBase::rowOrder / M.
            size_t   next_node ( size_t d, List <Map> & sg_iso_maps );
            bool     next_node_first ( size_t d, const std::function<bool(const Map&)> & accept );
            bool     find_next_match ( col_iter_t & col_iter, const col_iter_t & col_end );
            bool     build_M0  ( );
            bool     refine_M  ( );
            bool     refine_M ( size_t row_idx, Node * node_b );
            size_t   max_maps_ = 0;  // 0 = unlimited
            size_t   found_maps_ = 0;
    };   
   

}


#endif /* BNGCORE_ULLMANN_HPP_ */
