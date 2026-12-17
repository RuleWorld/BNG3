#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "compile/DelaySupport.hpp"

#include <cmath>
#include <limits>
#include <vector>

using bng::compile::ObservableHistoryBuffer;
using bng::compile::PendingCompletionQueue;
using bng::compile::safeDelayKnotTime;

TEST_CASE("safeDelayKnotTime never rounds below snapshot time", "[delay][support]") {
    const double tLarge = 1e8;
    const double tinyLag = 1e-6;
    const double knot = safeDelayKnotTime(tLarge, tinyLag);
    REQUIRE(knot - tinyLag >= tLarge);
    REQUIRE(knot > tLarge);
}

TEST_CASE("ObservableHistoryBuffer handles pre-history, multi-lag cursors, and pruning", "[delay][support]") {
    ObservableHistoryBuffer buf;
    buf.configure(2, {0.7, 0.3, 0.3, -1.0, 0.0});
    REQUIRE(buf.lags().size() == 2);
    REQUIRE(buf.lags()[0] == Catch::Approx(0.3));
    REQUIRE(buf.lags()[1] == Catch::Approx(0.7));

    const std::size_t idx03 = buf.findLagIndex(0.3);
    const std::size_t idx07 = buf.findLagIndex(0.7);
    REQUIRE(idx03 == 0);
    REQUIRE(idx07 == 1);

    buf.recordInitial(0.0, {100.0, 0.0});
    // Duplicate snapshot is elided.
    REQUIRE_FALSE(buf.recordIfChanged(0.05, {100.0, 0.0}));
    REQUIRE(buf.size() == 1);

    // State changes at t=0.1 and t=0.2.
    REQUIRE(buf.recordIfChanged(0.1, {90.0, 10.0}));
    REQUIRE(buf.recordIfChanged(0.2, {80.0, 20.0}));
    // Same-timestamp overwrite updates right-continuous value without adding a point.
    REQUIRE(buf.recordIfChanged(0.2, {75.0, 25.0}));
    REQUIRE(buf.size() == 3);

    // Next knot from t=0.2 is 0.1 + 0.3 = 0.4.
    REQUIRE(buf.nextKnotTime(0.2) == Catch::Approx(0.4));
    // Before t=0.4, both lags see initial state.
    REQUIRE(buf.valuesAtLagIndex(idx03)[0] == 100.0);
    REQUIRE(buf.valuesAtLagIndex(idx07)[0] == 100.0);

    // Advance to t=0.4: lag 0.3 moves to snapshot at t=0.1 (90), lag 0.7 stays at 100.
    REQUIRE(buf.advanceTo(0.4));
    REQUIRE(buf.valuesAtLagIndex(idx03)[0] == 90.0);
    REQUIRE(buf.valuesAtLagIndex(idx07)[0] == 100.0);
    REQUIRE(buf.nextKnotTime(0.4) == Catch::Approx(0.5));

    // Advance to t=0.8: lag 0.3 at t=0.2 (75), lag 0.7 at t=0.1 (90).
    // Snapshot at t=0.0 is now strictly behind minCursor (1) and must be pruned!
    REQUIRE(buf.advanceTo(0.8));
    REQUIRE(buf.valuesAtLagIndex(idx03)[0] == 75.0);
    REQUIRE(buf.valuesAtLagIndex(idx07)[0] == 90.0);
    REQUIRE(buf.size() == 2);

    // Arbitrary time lookup clamps pre-history and respects piecewise constancy.
    REQUIRE(buf.valuesAtTime(0.0)[0] == 90.0);
    REQUIRE(buf.valuesAtTime(0.15)[0] == 90.0);
    REQUIRE(buf.valuesAtTime(0.25)[0] == 75.0);

    // Stress test: 5000 snapshots with steady advancement must keep deque bounded.
    buf.configure(1, {0.5});
    buf.recordInitial(0.0, {0.0});
    for (int i = 1; i <= 5000; ++i) {
        const double t = 0.01 * static_cast<double>(i);
        buf.recordIfChanged(t, {static_cast<double>(i)});
        buf.advanceTo(t);
    }
    REQUIRE(buf.size() < 60);
    REQUIRE(buf.valuesAtLagIndex(0)[0] == Catch::Approx(4950.0));

    // Initial pre-history anchor at large t0 must not be overwritten by a fast event within tol.
    buf.configure(1, {1.0});
    const double t0 = 1e5;
    buf.recordInitial(t0, {10.0});
    REQUIRE(buf.recordIfChanged(t0 + 1e-11, {25.0}));
    REQUIRE(buf.size() == 2);
    REQUIRE(buf.valuesAtLagIndex(0)[0] == 10.0);
    REQUIRE(buf.nextKnotTime(t0) == Catch::Approx(t0 + 1.0));
    REQUIRE(buf.advanceTo(t0 + 1.0 + 1e-9));
    REQUIRE(buf.valuesAtLagIndex(0)[0] == 25.0);
}

TEST_CASE("PendingCompletionQueue enforces min-heap ordering and FIFO tie-breaking", "[delay][support]") {
    PendingCompletionQueue<int> q;
    REQUIRE(q.empty());
    REQUIRE(std::isinf(q.nextTime()));

    q.push(1.0, 10);
    q.push(0.5, 20);
    q.push(1.0, 30);
    q.push(1.0, 40);
    q.push(0.25, 50);

    REQUIRE(q.size() == 5);
    REQUIRE(q.pop().payload == 50);
    REQUIRE(q.pop().payload == 20);
    // Equal completionTime = 1.0 must pop in strict FIFO insertion order: 10, 30, 40.
    REQUIRE(q.pop().payload == 10);
    REQUIRE(q.pop().payload == 30);
    REQUIRE(q.pop().payload == 40);
    REQUIRE(q.empty());

    q.push(2.0, 99);
    q.clear();
    REQUIRE(q.empty());
}
