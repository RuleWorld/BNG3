#ifdef NDEBUG
#undef NDEBUG
#endif
#include "nfnext/adaptive_scheduler.hpp"
#include "nfnext/cache.hpp"
#include "nfnext/compiler.hpp"
#include "nfnext/compiled_model.hpp"
#include "nfnext/generic_matcher.hpp"
#include "nfnext/generic_state.hpp"
#include "nfnext/incremental_index.hpp"
#include "nfnext/counter_rng.hpp"
#include "nfnext/fenwick.hpp"
#include "nfnext/lattice.hpp"
#include "nfnext/rate_laws.hpp"
#include "nfnext/soa_arena.hpp"
#include "nfnext/function_vm.hpp"
#include "nfnext/scheduler.hpp"
#include "nfnext/trajectory.hpp"
#include "nfnext/transformation.hpp"

#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iostream>
#include <limits>
#include <set>

using namespace nfnext;

static std::filesystem::path uniqueCachePath(const char* stem) {
    const auto stamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    return std::filesystem::temp_directory_path() /
           (std::string(stem) + "-" + std::to_string(stamp) + ".nfir");
}

static ExpandedRuleIR makeElong(std::uint32_t i) {
    ExpandedRuleIR r;
    r.id = i - 1;
    r.name = "elongate_" + std::to_string(i);
    r.rate = 4.0 + 0.01 * i;
    r.predicates.push_back(PredicateIR{PredicateKind::PositionEq, 0, 0, static_cast<std::int32_t>(i), 0});
    r.predicates.push_back(PredicateIR{PredicateKind::NeighborFree, 0, 0, 1, 0});
    r.actions.push_back(ActionIR{ActionKind::MovePosition, 0, 0, 1, 0});
    return r;
}

int main() {
    {
        CounterRng a(123, 7), b(123, 7), c(123, 8);
        assert(a.u64(99) == b.u64(99));
        assert(a.u64(99) != c.u64(99));
    }
    {
        ParticleArena arena;
        auto x = arena.create(2, 4);
        assert(arena.alive(x));
        arena.destroy(x);
        assert(!arena.alive(x));
        auto y = arena.create(3, 9);
        assert(y.index == x.index && y.generation != x.generation);
    }
    {
        FenwickTree f(4);
        f.set(0, 1); f.set(1, 2); f.set(2, 3); f.set(3, 4);
        assert(f.total() == 10);
        assert(f.lowerBound(0.0) == 0);
        assert(f.lowerBound(1.0) == 1);
        assert(f.lowerBound(9.999) == 3);
    }
    {
        HierarchicalScheduler s({2, 3});
        s.set(0, 0, 1.0); s.set(0, 1, 2.0);
        s.set(1, 0, 3.0); s.set(1, 1, 0.0); s.set(1, 2, 4.0);
        assert(s.total() == 10.0);
        auto a = s.sample(0.5); assert(a.family == 0 && a.channel == 0);
        auto b = s.sample(3.1); assert(b.family == 1 && b.channel == 0);
        auto c = s.sample(9.9); assert(c.family == 1 && c.channel == 2);
    }
    {
        ModelIR m; m.model_name = "rasi-mini"; m.lattice_length = 32;
        for (std::uint32_t i = 1; i <= 20; ++i) m.expanded_rules.push_back(makeElong(i));
        ModelCompiler compiler;
        auto report = compiler.compile(m);
        assert(report.family_stats.input_rules == 20);
        assert(m.rule_families.size() == 1);
        assert(m.rule_families[0].coordinate_parameterized);
        assert(m.rule_families[0].begin_index == 1 && m.rule_families[0].end_index == 20);
        assert(m.rule_families[0].predicates[0].value == 0); // coordinate offset
        assert(m.preferred_backend == BackendKind::Lattice);
        assert(!m.dependencies.feature_to_families.empty());
        const auto cache = uniqueCachePath("nfnext-test");
        ModelCache::save(m, cache.string());
        auto loaded = ModelCache::load(cache.string());
        assert(loaded.rule_families.size() == 1);
        assert(loaded.fingerprint() == m.fingerprint());
        std::remove(cache.string().c_str());
    }
    {
        auto a = makeElong(1);
        auto b = makeElong(2);
        a.predicates.push_back(PredicateIR{PredicateKind::SiteStateEq, 0, 1, 7, 0});
        b.predicates.push_back(PredicateIR{PredicateKind::SiteStateEq, 0, 1, 8, 0});
        auto r = collapseIndexedRuleFamilies(std::vector<ExpandedRuleIR>{a, b});
        assert(r.families.size() == 2); // do not over-collapse state differences
    }
    {
        ModelIR m;
        RuleFamilyIR f;
        f.id = 0;
        f.name = "scoped";
        f.default_rate = 2.0;
        f.rate_law.kind = RateLawKind::Function;
        f.rate_law.expression = "k*Obs";
        f.predicates.push_back(PredicateIR::stateSet(0, 0, {1, 3, 5}));
        f.pattern.addNode(0);
        f.pattern.addNode(0);
        f.pattern.node(0).siteStateSet(0, {1, 3, 5});
        f.pattern.requireBond(0, 1, 1, 1);
        f.pattern.molecularity.push_back(MolecularityConstraint::sameComplex(0, 1));
        f.pattern.allowAlias(0, 1);
        f.pattern.requireConnectedTo(0, 1);
        f.pattern.markInterchangeable({0, 1});
        f.source_rules.push_back(0);
        m.rule_families.push_back(f);
        const auto before = m.fingerprint();
        const auto cache = uniqueCachePath("nfnext-semantic-family");
        ModelCache::save(m, cache.string());
        const auto loaded = ModelCache::load(cache.string());
        std::remove(cache.string().c_str());
        assert(loaded.fingerprint() == before);
        assert(loaded.rule_families[0].rate_law.expression == "k*Obs");
        assert(loaded.rule_families[0].predicates[0].state_set ==
               std::vector<std::int32_t>({1, 3, 5}));
        assert(loaded.rule_families[0].pattern.molecularity[0].kind ==
               MolecularityKind::SameComplex);
        assert(loaded.rule_families[0].pattern.nodes.size() == 2);
        assert(loaded.rule_families[0].pattern.nodes[0].constraints[0].states ==
               std::vector<std::int32_t>({1, 3, 5}));
        assert(loaded.rule_families[0].pattern.bonds.size() == 1);
        assert(loaded.rule_families[0].pattern.aliases.size() == 1);
        assert(loaded.rule_families[0].pattern.connected_to.size() == 1);
        assert(loaded.rule_families[0].pattern.interchangeable.size() == 1);
    }
    {
        ModelIR m;
        MoleculeTypeIR mt; mt.id = 0; mt.name = "A"; mt.sites = {SiteSpec{"x", {"u", "p"}}, SiteSpec{"b", {}}};
        m.molecule_types.push_back(mt);
        RuleFamilyIR f; f.id = 0; f.name = "local";
        f.predicates.push_back(PredicateIR{PredicateKind::SiteStateEq, 0, 0, 1, 0});
        f.predicates.push_back(PredicateIR{PredicateKind::SiteFree, 0, 1, 0, 0});
        m.rule_families.push_back(f);
        ModelCompiler::buildDependencies(m);
        CompiledModel cm(std::move(m));
        GenericGraphState g(cm.ir());
        auto a = g.create(0), b = g.create(0);
        g.setSiteState(a, 0, 1);
        assert(g.matchesLocal(a, cm.family(0).predicates));
        g.bind(a, 1, b, 1);
        assert(!g.matchesLocal(a, cm.family(0).predicates));
        g.unbind(a, 1);
        assert(g.matchesLocal(a, cm.family(0).predicates));
        const auto old = a; g.destroy(a); assert(!g.alive(old));
        auto reused = g.create(0); assert(reused.index == old.index && reused.generation != old.generation);
    }
    {
        GenomeLattice lattice({16, 2.0, false});
        lattice.place(0); lattice.place(3);
        assert(lattice.totalPropensity() == 4.0);
        auto r = lattice.run(20, 100.0, 42, 0);
        assert(r.events > 0 && r.events <= 20);
        assert(r.hops == r.events);
        assert(r.null_events == 0);
    }
    {
        LatticeConfig cfg; cfg.length = 20; cfg.hop_rate = 5.0; cfg.footprint = 3;
        cfg.initiation_rate = 2.0; cfg.termination_rate = 3.0;
        GenomeLattice lattice(cfg);
        assert(lattice.canInitiate());
        assert(lattice.initiate());
        assert(!lattice.canInitiate());
        assert(lattice.occupied(0) && lattice.occupied(1) && lattice.occupied(2));
        assert(lattice.isHead(0));
        assert(lattice.hop(0));
        assert(!lattice.occupied(0) && lattice.occupied(1) && lattice.occupied(3));
        auto r = lattice.run(1000, 1000.0, 1234, 2);
        assert(r.events > 0);
        assert(r.null_events == 0);
        assert(r.initiations + r.hops + r.terminations == r.events);
    }
    {
        TrajectoryRequest req;
        req.lattice = {64, 3.0, false};
        req.initial_positions = {0, 5, 10};
        req.max_events = 100;
        req.max_time = 50.0;
        req.seed = 777;
        auto serial = TrajectoryBatchRunner::run(req, 16, 1);
        auto parallel = TrajectoryBatchRunner::run(req, 16, 4);
        assert(serial.size() == parallel.size());
        for (std::size_t i = 0; i < serial.size(); ++i) {
            assert(serial[i].run.events == parallel[i].run.events);
            assert(serial[i].run.null_events == parallel[i].run.null_events);
            assert(serial[i].run.time == parallel[i].run.time);
        }
    }
    {
        // FenwickTree::lowerBound IEEE-754 non-associativity regression:
        // prefix(7) = (tree_[7] + tree_[6]) + tree_[4] = 1e16 + 2.0, while
        // the top-down walk accumulates ((tree_[4] + tree_[6]) + tree_[7]) = 1e16.
        // lowerBound must stay in-bounds and return a positive-weight index.
        FenwickTree f(7);
        f.set(3, 1e16);
        f.set(5, 1.0);
        f.set(6, 1.0);
        assert(f.total() > 1e16);
        const std::size_t idx = f.lowerBound(1e16);
        assert(idx < f.size());
        assert(f.value(idx) > 0.0);

        // Zero-weight tail regression: with trailing zero entries (idx < size()),
        // lowerBound must still clamp back to a strictly positive entry.
        FenwickTree fTail(10);
        fTail.set(5, 1.0);
        fTail.set(6, 1.0);
        fTail.set(3, 1e16);
        assert(fTail.total() > 1e16);
        const std::size_t tailIdx = fTail.lowerBound(1e16);
        assert(tailIdx < fTail.size());
        assert(fTail.value(tailIdx) > 0.0);
    }
    {
        // HierarchicalScheduler & AdaptiveScheduler boundary rounding regression.
        HierarchicalScheduler hs({1, 2});
        hs.set(0, 0, 1e15);
        hs.set(1, 0, 0.1);
        hs.set(1, 1, 0.1);
        const double tNear = std::nextafter(hs.total(), 0.0);
        const auto chosen = hs.sample(tNear);
        assert(chosen.family < 2);
        assert(hs.get(chosen.family, chosen.channel) > 0.0);

        AdaptiveScheduler as;
        as.reset({1, 2});
        as.set(0, 0, 1e15);
        as.set(1, 0, 0.1);
        as.set(1, 1, 0.1);
        const auto chosen2 = as.sample(std::nextafter(as.total(), 0.0));
        assert(chosen2.family < 2);
    }
    {
        // StrictCounterRng::exponential must reject NaN rates.
        StrictCounterRng rng(1, 2);
        bool threw = false;
        try {
            (void)rng.exponential(0, std::numeric_limits<double>::quiet_NaN());
        } catch (const RngDomainError&) {
            threw = true;
        }
        assert(threw);
    }
    {
        // MichaelisMentenRateLaw: reject negative/NaN substrate; avoid vmax*S overflow.
        MichaelisMentenRateLaw mm(1e200, 1.0);
        RateContext ctx;
        ctx.substrate_count = 1e200;
        const double rate = mm.evaluate(ctx);
        assert(std::isfinite(rate) && std::abs(rate - 1e200) <= 1e186);

        bool threwNeg = false;
        ctx.substrate_count = -0.5;
        try {
            (void)mm.evaluate(ctx);
        } catch (const RateLawError&) {
            threwNeg = true;
        }
        assert(threwNeg);

        bool threwInfEnergy = false;
        try {
            EnergyRateLaw bad(std::numeric_limits<double>::infinity(), 1.0, 0.0);
            (void)bad;
        } catch (const RateLawError&) {
            threwInfEnergy = true;
        }
        assert(threwInfEnergy);
    }
    {
        // GenomeLattice must reject non-finite rates.
        LatticeConfig cfg;
        cfg.length = 4;
        cfg.hop_rate = std::numeric_limits<double>::infinity();
        bool threw = false;
        try {
            GenomeLattice bad(cfg);
            (void)bad;
        } catch (const std::invalid_argument&) {
            threw = true;
        }
        assert(threw);
    }
    {
        // GenericGraphState fast slot accessors and bound_site_counts_ consistency
        // across bind, unbind, destroy-while-bound, and slot reuse.
        ModelIR m;
        m.molecule_types.push_back(MoleculeTypeIR{
            0, "A", {SiteSpec{"x", {"u", "p"}}, SiteSpec{"y", {}}}});
        m.molecule_types.push_back(MoleculeTypeIR{
            1, "B", {SiteSpec{"b", {}}}});
        GenericGraphState st(m);
        const auto a = st.create(0, 0);
        const auto b = st.create(1, 0);
        assert(!st.anySiteBound(a) && st.boundSiteCount(a) == 0);
        assert(!st.anySiteBoundAtSlot(a.index) && st.boundSiteCountAtSlot(a.index) == 0);
        assert(st.complexIdAtSlot(a.index) == a.index);
        st.setSiteState(a, 0, 1);
        assert(st.siteStateAtSlot(a.index, 0) == 1);
        assert(st.siteStateAtOffset(st.slotBase(a.index) + 0) == 1);

        st.bind(a, 1, b, 0);
        assert(st.anySiteBound(a) && st.boundSiteCount(a) == 1);
        assert(st.anySiteBoundAtSlot(b.index) && st.boundSiteCountAtSlot(b.index) == 1);
        assert(st.boundAtSlot(a.index, 1) && !st.boundAtSlot(a.index, 0));
        assert(st.bondAtSlot(a.index, 1).particle == b && st.bondAtSlot(a.index, 1).site == 0);
        assert(st.complexIdAtSlot(a.index) == st.complexIdAtSlot(b.index));

        // Destroying b while bound must cleanly decrement a's bound site count.
        st.destroy(b);
        assert(!st.anySiteBound(a) && st.boundSiteCount(a) == 0);
        assert(!st.anySiteBoundAtSlot(a.index));
        assert(st.complexIdAtSlot(a.index) == a.index);

        // Slot reuse must reset bound_site_counts_ to 0.
        const auto b2 = st.create(1, 0);
        assert(b2.index == b.index && b2.generation != b.generation);
        assert(!st.anySiteBoundAtSlot(b2.index) && st.boundSiteCountAtSlot(b2.index) == 0);
        st.bind(a, 1, b2, 0);
        assert(st.boundSiteCountAtSlot(a.index) == 1 && st.boundSiteCountAtSlot(b2.index) == 1);
        st.unbind(a, 1);
        assert(st.boundSiteCountAtSlot(a.index) == 0 && st.boundSiteCountAtSlot(b2.index) == 0);
    }
    {
        // GenericMatcher flat_site_maps and countIndependentInto consistency on duplicate-site molecules.
        ModelIR m;
        m.molecule_types.push_back(MoleculeTypeIR{
            0, "L", {SiteSpec{"l", {}}, SiteSpec{"l", {}}}});
        m.molecule_types.push_back(MoleculeTypeIR{
            1, "R", {SiteSpec{"r", {}}}});
        GenericGraphState st(m);
        const auto l0 = st.create(0, 0);
        const auto l1 = st.create(0, 0);
        const auto r0 = st.create(1, 0);
        st.bind(l1, 0, r0, 0); // l1 has one bound site, one free site

        // Pattern: L(l,l) + R(r) with both l sites mentioned (triggers flat_site_maps).
        PatternIR pat;
        PatternIR::Node nL;
        nL.molecule_type = 0;
        nL.constraints.push_back({PatternIR::SiteConstraintKind::Free, 0, 0, {}});
        nL.constraints.push_back({PatternIR::SiteConstraintKind::Free, 1, 0, {}});
        PatternIR::Node nR;
        nR.molecule_type = 1;
        nR.constraints.push_back({PatternIR::SiteConstraintKind::Free, 0, 0, {}});
        pat.nodes.push_back(nL);
        pat.nodes.push_back(nR);

        GenericMatcher matcher(m);
        IndependentMatchCount out;
        // Reusable-buffer call when R(r) has 0 free candidates.
        assert(matcher.countIndependentInto(pat, st, nullptr, out));
        assert(out.count == 0);

        const auto r1 = st.create(1, 0);
        assert(matcher.countIndependentInto(pat, st, nullptr, out));
        // l0 matches in 2 site permutations ([0,1] and [1,0]); r1 matches 1 way => 2 matches.
        assert(out.count == 2);
        assert(out.pools[0].particles.size() == 2);
        assert(out.pools[0].hasFlatSiteMaps() && out.pools[0].site_map_stride == 2);
        assert(out.pools[0].flat_site_maps.size() == 4);
        assert(out.pools[0].particles[0] == l0 && out.pools[0].particles[1] == l0);
        assert(out.pools[1].particles.size() == 1 && out.pools[1].particles[0] == r1);
        // Verify the two flat site maps are distinct permutations of {0, 1}.
        const std::uint16_t a0 = out.pools[0].flat_site_maps[0];
        const std::uint16_t a1 = out.pools[0].flat_site_maps[1];
        const std::uint16_t b0 = out.pools[0].flat_site_maps[2];
        const std::uint16_t b1 = out.pools[0].flat_site_maps[3];
        assert(a0 != a1 && b0 != b1 && a0 != b0);
    }
    {
        // Randomized equivalence fuzz test: IncrementalRuleIndex vs brute-force GenericMatcher
        // across creates, destroys, slot reuse with type change, state flips, binds, unbinds,
        // compartment moves, duplicate sites, and homodimer/heterodimer simple bonds.
        ModelIR m;
        m.compartments.push_back(CompartmentIR{0, "EC", 3, 1.0, std::nullopt});
        m.compartments.push_back(CompartmentIR{1, "PM", 2, 1.0, 0});
        m.molecule_types.push_back(MoleculeTypeIR{
            0, "A", {SiteSpec{"s", {"u", "p"}}, SiteSpec{"b", {}}}});
        m.molecule_types.push_back(MoleculeTypeIR{
            1, "L", {SiteSpec{"l", {}}, SiteSpec{"l", {}}, SiteSpec{"l", {}}}});
        m.molecule_types.push_back(MoleculeTypeIR{
            2, "R", {SiteSpec{"r", {}}, SiteSpec{"r", {}}}});

        // Patterns to track:
        // P0: A(s~u, b) @EC
        PatternIR p0;
        p0.nodes.push_back({0, {{PatternIR::SiteConstraintKind::State, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Free, 1, 0, {}}}, 0, {}});
        // P1: A(s~p, b!+)
        PatternIR p1;
        p1.nodes.push_back({0, {{PatternIR::SiteConstraintKind::State, 0, 1, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        // P2: L(l, l) (dup-site with 2 mentioned sites)
        PatternIR p2;
        p2.nodes.push_back({1, {{PatternIR::SiteConstraintKind::Free, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Free, 1, 0, {}}}, std::nullopt, {}});
        // P3: L(l, l!+) (dup-site with 2 mentioned sites, one free one bound)
        PatternIR p3;
        p3.nodes.push_back({1, {{PatternIR::SiteConstraintKind::Free, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        // P4: R(r) (dup-site with 1 mentioned site)
        PatternIR p4;
        p4.nodes.push_back({2, {{PatternIR::SiteConstraintKind::Free, 0, 0, {}}}, std::nullopt, {}});
        // B0: A(s~u, b!1).R(r!1) (non-dup + dup simple bond)
        PatternIR b0;
        b0.nodes.push_back({0, {{PatternIR::SiteConstraintKind::State, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        b0.nodes.push_back({2, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}}}, std::nullopt, {}});
        b0.bonds.push_back({0, 1, 1, 0});
        // B1: L(l!1).R(r!1) (dup + dup simple bond)
        PatternIR b1;
        b1.nodes.push_back({1, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}}}, std::nullopt, {}});
        b1.nodes.push_back({2, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}}}, std::nullopt, {}});
        b1.bonds.push_back({0, 0, 1, 0});
        // B2: A(b!1).A(b!1) (homodimer self-type simple bond)
        PatternIR b2;
        b2.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        b2.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        b2.bonds.push_back({0, 1, 1, 1});

        GenericGraphState st(m);
        for (int i = 0; i < 6; ++i) st.create(0, static_cast<CompartmentId>(i % 2));
        for (int i = 0; i < 4; ++i) st.create(1, 0);
        for (int i = 0; i < 5; ++i) st.create(2, 1);

        GenericMatcher matcher(m);
        IncrementalRuleIndex idx(m);
        const std::vector<std::uint16_t> relP2{0};
        const auto id0 = idx.registerSingleNode(p0, 0, nullptr);
        const auto id1 = idx.registerSingleNode(p1, 0, nullptr);
        const auto id2 = idx.registerSingleNode(p2, 0, nullptr);
        const auto id2Rel = idx.registerSingleNode(p2, 0, &relP2);
        const auto id3 = idx.registerSingleNode(p3, 0, nullptr);
        const auto id4 = idx.registerSingleNode(p4, 0, nullptr);
        const auto bid0 = idx.registerSimpleBond(b0);
        const auto bid1 = idx.registerSimpleBond(b1);
        const auto bid2 = idx.registerSimpleBond(b2);
        assert(id0 != IncrementalRuleIndex::kNone && id1 != IncrementalRuleIndex::kNone &&
               id2 != IncrementalRuleIndex::kNone && id2Rel != IncrementalRuleIndex::kNone &&
               id3 != IncrementalRuleIndex::kNone && id4 != IncrementalRuleIndex::kNone &&
               bid0 != IncrementalRuleIndex::kNone && bid1 != IncrementalRuleIndex::kNone &&
               bid2 != IncrementalRuleIndex::kNone);
        idx.initialize(st);

        auto verifySingle = [&](std::uint32_t listId, const PatternIR& pat,
                                const std::vector<std::uint16_t>* relPtr) {
            NodeCandidatePool ref;
            assert(matcher.collectSingleNodeCandidates(pat, 0, st, relPtr, ref));
            const auto& inc = idx.singleList(listId);
            assert(inc.size() == ref.particles.size());
            std::vector<std::pair<std::uint32_t, std::vector<std::uint16_t>>> refSet, incSet;
            const auto& mt = m.molecule_types[pat.nodes[0].molecule_type];
            for (std::size_t i = 0; i < ref.particles.size(); ++i) {
                std::vector<std::uint16_t> sm;
                if (ref.hasFlatSiteMaps()) {
                    sm.assign(ref.flat_site_maps.begin() + static_cast<std::ptrdiff_t>(i * ref.site_map_stride),
                              ref.flat_site_maps.begin() + static_cast<std::ptrdiff_t>((i + 1) * ref.site_map_stride));
                } else if (ref.single_mentioned_site != 0xFFFFu) {
                    sm.resize(mt.sites.size());
                    std::iota(sm.begin(), sm.end(), static_cast<std::uint16_t>(0));
                    sm[ref.single_mentioned_site] = ref.concrete_sites[i];
                }
                refSet.emplace_back(ref.particles[i].index, std::move(sm));
            }
            std::size_t refBoundCount = 0;
            for (const auto p : ref.particles) if (st.anySiteBound(p)) ++refBoundCount;
            assert(inc.boundParticles().size() == refBoundCount);
            for (std::size_t i = 0; i < inc.size(); ++i) {
                std::vector<std::uint16_t> sm;
                if (inc.hasSiteMaps()) inc.appendSiteMapAt(i, mt, sm);
                incSet.emplace_back(inc.particles()[i].index, std::move(sm));
            }
            std::sort(refSet.begin(), refSet.end());
            std::sort(incSet.begin(), incSet.end());
            assert(refSet == incSet);
        };
        auto verifyBond = [&](std::uint32_t blId, const PatternIR& pat) {
            const auto ref = matcher.countAndSampleSimpleBond(pat, st, 0.5);
            assert(ref.has_value());
            const auto& bl = idx.bondList(blId);
            assert(bl.size() == ref->first);
            // Also verify countMatches agrees.
            assert(bl.size() == matcher.countMatches(pat, st));
        };

        std::uint64_t rngState = 0xCAFEBABE12345678ULL;
        auto nextRand = [&]() -> std::uint64_t {
            rngState ^= rngState << 13;
            rngState ^= rngState >> 7;
            rngState ^= rngState << 17;
            return rngState;
        };

        for (int step = 0; step < 300; ++step) {
            const auto live = st.liveParticles();
            const int op = static_cast<int>(nextRand() % 7);
            if (op == 0 || live.size() < 4) {
                const TypeId t = static_cast<TypeId>(nextRand() % 3);
                const CompartmentId c = static_cast<CompartmentId>(nextRand() % 2);
                st.create(t, c);
            } else if (op == 1 && live.size() > 6) {
                const auto p = live[nextRand() % live.size()];
                st.destroy(p);
                // Immediately reuse freed slot with potentially different type.
                if (nextRand() % 2 == 0) {
                    st.create(static_cast<TypeId>(nextRand() % 3), static_cast<CompartmentId>(nextRand() % 2));
                }
            } else if (op == 2) {
                const auto p = live[nextRand() % live.size()];
                if (st.type(p) == 0) st.setSiteState(p, 0, static_cast<std::int32_t>(nextRand() % 2));
            } else if (op == 3) {
                const auto p = live[nextRand() % live.size()];
                st.setCompartment(p, static_cast<CompartmentId>(nextRand() % 2));
            } else if (op == 4 || op == 5) {
                const auto p1 = live[nextRand() % live.size()];
                const auto p2 = live[nextRand() % live.size()];
                if (p1 != p2) {
                    const auto sc1 = m.molecule_types[st.type(p1)].sites.size();
                    const auto sc2 = m.molecule_types[st.type(p2)].sites.size();
                    const std::uint16_t s1 = (st.type(p1) == 0) ? 1 : static_cast<std::uint16_t>(nextRand() % sc1);
                    const std::uint16_t s2 = (st.type(p2) == 0) ? 1 : static_cast<std::uint16_t>(nextRand() % sc2);
                    if (!st.bound(p1, s1) && !st.bound(p2, s2)) st.bind(p1, s1, p2, s2);
                }
            } else {
                const auto p = live[nextRand() % live.size()];
                const auto sc = m.molecule_types[st.type(p)].sites.size();
                for (std::uint16_t s = 0; s < sc; ++s) {
                    if (st.bound(p, s)) { st.unbind(p, s); break; }
                }
            }
            idx.sync(st);
            verifySingle(id0, p0, nullptr);
            verifySingle(id1, p1, nullptr);
            verifySingle(id2, p2, nullptr);
            verifySingle(id2Rel, p2, &relP2);
            verifySingle(id3, p3, nullptr);
            verifySingle(id4, p4, nullptr);
            verifyBond(bid0, b0);
            verifyBond(bid1, b1);
            verifyBond(bid2, b2);
        }
    }
    // Randomized equivalence test for ConnectedPatternList (3-node chain, dup-site multi-mentioned bond,
    // and context-node relevant-site deduplication).
    {
        ModelIR m;
        // Type 0: A(s~u~p, b1, b2)
        m.molecule_types.push_back(MoleculeTypeIR{0, "A", {
            {"s", {"u", "p"}}, {"b1", {}}, {"b2", {}}
        }});
        // Type 1: L(r, r, r) (trivalent duplicate-site ligand like TLBR)
        m.molecule_types.push_back(MoleculeTypeIR{1, "L", {
            {"r", {}}, {"r", {}}, {"r", {}}
        }});
        // Type 2: R(l, l) (bivalent duplicate-site receptor like TLBR)
        m.molecule_types.push_back(MoleculeTypeIR{2, "R", {
            {"l", {}}, {"l", {}}
        }});

        // C0: 3-node chain A(s~u,b1!1).A(b2!1,b1!2).A(b2!2) (no dedup)
        PatternIR c0;
        c0.nodes.push_back({0, {{PatternIR::SiteConstraintKind::State, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c0.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 2, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c0.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 2, 0, {}}}, std::nullopt, {}});
        c0.bonds.push_back({0, 1, 1, 2});
        c0.bonds.push_back({1, 1, 2, 2});

        // C1: TLBR-style R(l!1).L(r!1,r,r) with dup-site relSites dedup (both nodes relevant, only bound sites relevant)
        PatternIR c1;
        c1.nodes.push_back({2, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}}}, std::nullopt, {}});
        c1.nodes.push_back({1, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Free, 1, 0, {}},
                                {PatternIR::SiteConstraintKind::Free, 2, 0, {}}}, std::nullopt, {}});
        c1.bonds.push_back({0, 0, 1, 0});
        const std::vector<bool> rnC1{true, true};
        const std::vector<std::vector<std::uint16_t>> rsC1{{0}, {0}};

        // C2: 3-node chain A(s~p,b1!1).L(r!1,r!2).R(l!2) with hasContextNode=true (only node 2 R is relevant)
        PatternIR c2;
        c2.nodes.push_back({0, {{PatternIR::SiteConstraintKind::State, 0, 1, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c2.nodes.push_back({1, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c2.nodes.push_back({2, {{PatternIR::SiteConstraintKind::Bound, 0, 0, {}}}, std::nullopt, {}});
        c2.bonds.push_back({0, 1, 1, 0});
        c2.bonds.push_back({1, 1, 2, 0});
        const std::vector<bool> rnC2{false, false, true};
        const std::vector<std::vector<std::uint16_t>> rsC2{{}, {}, {0}};

        // C3: Cyclic 3-node triangle A(b1!1,b2!2).A(b2!1,b1!3).A(b2!3,b1!2) (tests back_edges)
        PatternIR c3;
        c3.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 1, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 2, 0, {}}}, std::nullopt, {}});
        c3.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 2, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c3.nodes.push_back({0, {{PatternIR::SiteConstraintKind::Bound, 2, 0, {}},
                                {PatternIR::SiteConstraintKind::Bound, 1, 0, {}}}, std::nullopt, {}});
        c3.bonds.push_back({0, 1, 1, 2});
        c3.bonds.push_back({1, 1, 2, 2});
        c3.bonds.push_back({2, 1, 0, 2});

        GenericGraphState st(m);
        for (int i = 0; i < 6; ++i) st.create(0);
        for (int i = 0; i < 5; ++i) st.create(1);
        for (int i = 0; i < 5; ++i) st.create(2);

        GenericMatcher matcher(m);
        IncrementalRuleIndex idx(m);
        const auto cid0 = idx.registerConnectedPattern(c0, nullptr, nullptr);
        const auto cid1 = idx.registerConnectedPattern(c1, &rnC1, &rsC1);
        const auto cid2 = idx.registerConnectedPattern(c2, &rnC2, &rsC2);
        const auto cid3 = idx.registerConnectedPattern(c3, nullptr, nullptr);
        assert(cid0 != IncrementalRuleIndex::kNone);
        assert(cid1 != IncrementalRuleIndex::kNone);
        assert(cid2 != IncrementalRuleIndex::kNone);
        assert(cid3 != IncrementalRuleIndex::kNone);
        idx.initialize(st, &matcher);

        auto buildKey = [](const Embedding& emb,
                           const std::vector<bool>* rn,
                           const std::vector<std::vector<std::uint16_t>>* rs) {
            std::vector<std::uint32_t> k;
            for (std::size_t u = 0; u < emb.particles().size(); ++u) {
                if (rn && u < rn->size() && !(*rn)[u]) continue;
                k.push_back(emb.particle(u).index);
            }
            k.push_back(0xFFFFFFFFu);
            if (emb.hasSiteMaps()) {
                for (std::size_t u = 0; u < emb.siteMaps().size(); ++u) {
                    if (rn && u < rn->size() && !(*rn)[u]) continue;
                    if (rs && u < rs->size()) {
                        for (const auto s : (*rs)[u]) {
                            if (s < emb.siteMaps()[u].size()) k.push_back(emb.siteMaps()[u][s]);
                        }
                    } else {
                        for (const auto s : emb.siteMaps()[u]) k.push_back(s);
                    }
                }
            }
            return k;
        };

        auto verifyConn = [&](std::uint32_t clId, const PatternIR& pat,
                              const std::vector<bool>* rn,
                              const std::vector<std::vector<std::uint16_t>>* rs) {
            auto ref = matcher.enumerate(pat, st);
            std::set<std::vector<std::uint32_t>> refKeys;
            std::vector<std::vector<std::uint32_t>> refMultiset;
            for (const auto& e : ref) {
                auto k = buildKey(e, rn, rs);
                if (rn != nullptr) refKeys.insert(std::move(k));
                else refMultiset.push_back(std::move(k));
            }
            const auto& cl = idx.connectedList(clId);
            if (rn != nullptr) {
                std::set<std::vector<std::uint32_t>> incKeys;
                for (const auto& e : cl.embeddings) incKeys.insert(buildKey(e, rn, rs));
                assert(cl.size() == incKeys.size());
                assert(incKeys == refKeys);
            } else {
                std::vector<std::vector<std::uint32_t>> incMultiset;
                for (const auto& e : cl.embeddings) incMultiset.push_back(buildKey(e, nullptr, nullptr));
                std::sort(refMultiset.begin(), refMultiset.end());
                std::sort(incMultiset.begin(), incMultiset.end());
                assert(incMultiset == refMultiset);
            }
        };

        std::uint64_t rngState = 0x1234ABCD5678EF90ULL;
        auto nextRand = [&]() -> std::uint64_t {
            rngState ^= rngState << 13;
            rngState ^= rngState >> 7;
            rngState ^= rngState << 17;
            return rngState;
        };

        for (int step = 0; step < 300; ++step) {
            const auto live = st.liveParticles();
            const int op = static_cast<int>(nextRand() % 8);
            if (op == 0 || live.size() < 6) {
                st.create(static_cast<TypeId>(nextRand() % 3));
            } else if (op == 1 && live.size() > 10) {
                const auto p = live[nextRand() % live.size()];
                st.destroy(p);
                if (nextRand() % 2 == 0) st.create(static_cast<TypeId>(nextRand() % 3));
            } else if (op == 2) {
                const auto p = live[nextRand() % live.size()];
                if (st.type(p) == 0) st.setSiteState(p, 0, static_cast<std::int32_t>(nextRand() % 2));
            } else if (op <= 5) {
                const auto p1 = live[nextRand() % live.size()];
                const auto p2 = live[nextRand() % live.size()];
                if (p1 != p2) {
                    const auto sc1 = m.molecule_types[st.type(p1)].sites.size();
                    const auto sc2 = m.molecule_types[st.type(p2)].sites.size();
                    const std::uint16_t s1 = (st.type(p1) == 0)
                        ? static_cast<std::uint16_t>(1 + (nextRand() % 2))
                        : static_cast<std::uint16_t>(nextRand() % sc1);
                    const std::uint16_t s2 = (st.type(p2) == 0)
                        ? static_cast<std::uint16_t>(1 + (nextRand() % 2))
                        : static_cast<std::uint16_t>(nextRand() % sc2);
                    if (!st.bound(p1, s1) && !st.bound(p2, s2)) st.bind(p1, s1, p2, s2);
                }
            } else {
                const auto p = live[nextRand() % live.size()];
                const auto sc = m.molecule_types[st.type(p)].sites.size();
                for (std::uint16_t s = 0; s < sc; ++s) {
                    if (st.bound(p, s)) { st.unbind(p, s); break; }
                }
            }
            idx.sync(st, &matcher);
            verifyConn(cid0, c0, nullptr, nullptr);
            verifyConn(cid1, c1, &rnC1, &rsC1);
            verifyConn(cid2, c2, &rnC2, &rsC2);
            verifyConn(cid3, c3, nullptr, nullptr);
        }
    }
    // Randomized equivalence test for incremental complexId, sameComplex, cyclomaticNumber, and stillConnectedWithoutBond.
    {
        ModelIR m;
        m.molecule_types.push_back(MoleculeTypeIR{0, "M", {
            {"a", {}}, {"b", {}}, {"c", {}}, {"d", {}}
        }});
        GenericGraphState st(m);
        for (int i = 0; i < 16; ++i) st.create(0);

        auto bruteComplexId = [&](ParticleId start) -> std::uint32_t {
            std::vector<ParticleId> members;
            st.complexMembers(start, members);
            std::uint32_t mn = start.index;
            for (const auto p : members) mn = std::min(mn, p.index);
            return mn;
        };
        auto bruteCyclomatic = [&]() -> std::size_t {
            const auto live = st.liveParticles();
            std::size_t V = live.size();
            std::size_t halfE = 0;
            std::set<std::uint32_t> comps;
            for (const auto p : live) {
                comps.insert(bruteComplexId(p));
                for (std::uint16_t s = 0; s < 4; ++s) {
                    if (st.bound(p, s)) ++halfE;
                }
            }
            const std::size_t E = halfE / 2;
            const std::size_t C = comps.size();
            assert(E + C >= V);
            return E + C - V;
        };
        auto bruteConnectedWithout = [&](ParticleId a, std::uint16_t sa, ParticleId b, std::uint16_t sb) -> bool {
            if (a == b) return true;
            std::set<std::uint32_t> vis;
            std::vector<ParticleId> q{a};
            vis.insert(a.index);
            for (std::size_t h = 0; h < q.size(); ++h) {
                const auto cur = q[h];
                for (std::uint16_t s = 0; s < 4; ++s) {
                    if ((cur == a && s == sa) || (cur == b && s == sb)) continue;
                    if (!st.bound(cur, s)) continue;
                    const auto nb = st.bond(cur, s).particle;
                    if (nb == b) return true;
                    if (vis.insert(nb.index).second) q.push_back(nb);
                }
            }
            return false;
        };

        std::uint64_t rngState = 0xDEADBEEF01234567ULL;
        auto nextRand = [&]() -> std::uint64_t {
            rngState ^= rngState << 13;
            rngState ^= rngState >> 7;
            rngState ^= rngState << 17;
            return rngState;
        };

        for (int step = 0; step < 400; ++step) {
            const auto live = st.liveParticles();
            const int op = static_cast<int>(nextRand() % 10);
            if (op == 0 || live.size() < 4) {
                st.create(0);
            } else if (op == 1 && live.size() > 8) {
                st.destroy(live[nextRand() % live.size()]);
            } else if (op <= 6) {
                // Bind (including occasional self-bonds and multi-bonds/cycles)
                const auto p1 = live[nextRand() % live.size()];
                const auto p2 = live[nextRand() % live.size()];
                const std::uint16_t s1 = static_cast<std::uint16_t>(nextRand() % 4);
                const std::uint16_t s2 = static_cast<std::uint16_t>(nextRand() % 4);
                if (!(p1 == p2 && s1 == s2) && !st.bound(p1, s1) && !st.bound(p2, s2)) {
                    st.bind(p1, s1, p2, s2);
                }
            } else {
                const auto p = live[nextRand() % live.size()];
                for (std::uint16_t s = 0; s < 4; ++s) {
                    if (st.bound(p, s)) { st.unbind(p, s); break; }
                }
            }

            const auto nowLive = st.liveParticles();
            const std::size_t expCyc = bruteCyclomatic();
            assert(st.cyclomaticNumber() == expCyc);
            assert(st.hasNoCycles() == (expCyc == 0));
            assert(st.hasCycleInCurrentState() == (expCyc > 0));
            for (const auto p : nowLive) {
                const auto expCid = bruteComplexId(p);
                assert(st.complexId(p) == expCid);
                assert(st.complexIdAtSlot(p.index) == expCid);
            }
            for (std::size_t i = 0; i < nowLive.size(); ++i) {
                for (std::size_t j = i; j < nowLive.size(); ++j) {
                    assert(st.sameComplex(nowLive[i], nowLive[j]) ==
                           (bruteComplexId(nowLive[i]) == bruteComplexId(nowLive[j])));
                }
                for (std::uint16_t s = 0; s < 4; ++s) {
                    if (st.bound(nowLive[i], s)) {
                        const auto b = st.bond(nowLive[i], s);
                        assert(st.stillConnectedWithoutBond(nowLive[i], s, b.particle, b.site) ==
                               bruteConnectedWithout(nowLive[i], s, b.particle, b.site));
                    }
                }
            }
        }
    }
    // Focused regression test for applyTransformationDirect (single-op, multi-op,
    // created-molecule capture, error semantics, and transactional fallback).
    {
        ModelIR m;
        m.molecule_types.push_back(MoleculeTypeIR{
            0, "A", {{"s", {"u", "p"}}, {"b", {}}}, false});
        m.molecule_types.push_back(MoleculeTypeIR{
            1, "B", {{"b", {}}}, false});
        GenericGraphState st(m);
        const auto a = st.create(0);
        const auto b = st.create(1);

        // Single-op SetState
        TransformationIR irSet;
        irSet.setState(0, 0, 1);
        const auto cSet = compileTransformation(irSet, m);
        std::array<ParticleId, 1> p1{a};
        applyTransformationDirect(cSet, p1.data(), 1, nullptr, st);
        assert(st.siteState(a, 0) == 1);

        // Single-op AddBond + error on double bind
        TransformationIR irBind;
        irBind.addBond(0, 1, 1, 0);
        const auto cBind = compileTransformation(irBind, m);
        std::array<ParticleId, 2> p2{a, b};
        applyTransformationDirect(cBind, p2.data(), 2, nullptr, st);
        assert(st.bound(a, 1) && st.bond(a, 1).particle == b);
        bool threwBind = false;
        try {
            applyTransformationDirect(cBind, p2.data(), 2, nullptr, st);
        } catch (const TransformationError&) {
            threwBind = true;
        }
        assert(threwBind);

        // Multi-op DeleteBond + SetState + CreateMolecule + AddBondExistingToCreated
        TransformationIR irMulti;
        irMulti.deleteBond(0, 1, 1, 0);
        irMulti.setState(0, 0, 0);
        const auto cid = irMulti.createMolecule(1, {}, 0);
        irMulti.addBondExistingToCreated(0, 1, cid, 0);
        const auto cMulti = compileTransformation(irMulti, m);
        std::vector<std::pair<CreatedMoleculeId, ParticleId>> created;
        applyTransformationDirect(cMulti, p2.data(), 2, nullptr, st, &created);
        assert(created.size() == 1 && created[0].first == cid);
        assert(!st.bound(b, 0));
        assert(st.siteState(a, 0) == 0);
        assert(st.bond(a, 1).particle == created[0].second);

        // Stale particle rejection without mutating state
        st.destroy(b);
        bool threwStale = false;
        try {
            applyTransformationDirect(cBind, p2.data(), 2, nullptr, st);
        } catch (const StaleEmbeddingError&) {
            threwStale = true;
        }
        assert(threwStale);
    }

    // Focused regression test for slot-indexed FunctionEnvironment & CompiledFunction.
    {
        FunctionEnvironment env1;
        env1.addParameter("k", 2.0, 0);
        env1.addObservable("obs_0", 3.0, 0);
        FunctionCompiler fc;
        const auto fn = fc.compile("k * obs_0 + 1", env1);
        assert(fn.evaluate(env1) == 7.0);

        const auto obsSlot = env1.slotFor("obs_0");
        assert(obsSlot != FunctionEnvironment::kInvalidSlot);
        env1.setSlot(obsSlot, 5.0);
        assert(fn.evaluate(env1) == 11.0);
        assert(env1.value("obs_0") == 5.0);

        // Cross-environment fallback when symbol layout differs
        FunctionEnvironment env2;
        env2.addObservable("obs_0", 10.0, 0);
        env2.addParameter("k", 4.0, 0);
        assert(fn.evaluate(env2) == 41.0);

        // Shadowing an observable with a parameter invalidates bound layout safely
        env1.addParameter("obs_0", 100.0, 1);
        assert(fn.evaluate(env1) == 201.0);
    }
    std::cout << "nfnext tests: PASS\n";
    return 0;
}
