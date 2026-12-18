#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace bng::compile {

/// Compute a future knot time `t + lag` guaranteed not to round below `t` when
/// `lag` is subtracted back, matching the piecewise-constant CTMC knot rule.
inline double safeDelayKnotTime(double snapshotTime, double lag) noexcept {
    double knot = snapshotTime + lag;
    if (knot - lag < snapshotTime) {
        knot = std::nextafter(knot, std::numeric_limits<double>::infinity());
    }
    return knot;
}

/// Compact piecewise-constant observable history buffer with O(1) amortized
/// per-lag cursor advancement and automatic prefix pruning.
class ObservableHistoryBuffer {
public:
    struct Snapshot {
        double time = 0.0;
        std::vector<double> values;
    };

    void configure(std::size_t numTrackedObservables,
                   const std::vector<double>& positiveLags) {
        numTracked_ = numTrackedObservables;
        lags_.clear();
        lags_.reserve(positiveLags.size());
        for (double lag : positiveLags) {
            if (lag > 0.0 && std::isfinite(lag)) {
                lags_.push_back(lag);
            }
        }
        std::sort(lags_.begin(), lags_.end());
        lags_.erase(std::unique(lags_.begin(), lags_.end()), lags_.end());
        reset();
    }

    void reset() {
        snapshots_.clear();
        baseIndex_ = 0;
        cursors_.assign(lags_.size(), 0);
    }

    bool empty() const noexcept { return snapshots_.empty(); }
    std::size_t size() const noexcept { return snapshots_.size(); }
    std::size_t numTracked() const noexcept { return numTracked_; }
    const std::vector<double>& lags() const noexcept { return lags_; }

    /// Return the lag index for an exact positive lag value, or npos if absent.
    std::size_t findLagIndex(double lag) const noexcept {
        auto it = std::lower_bound(lags_.begin(), lags_.end(), lag);
        if (it != lags_.end() && *it == lag) {
            return static_cast<std::size_t>(it - lags_.begin());
        }
        return static_cast<std::size_t>(-1);
    }

    void recordInitial(double t0, std::vector<double> values) {
        reset();
        snapshots_.push_back(Snapshot{t0, std::move(values)});
    }

    /// Record a new snapshot only if at least one tracked observable changed.
    bool recordIfChanged(double t, const std::vector<double>& values) {
        if (snapshots_.empty()) {
            snapshots_.push_back(Snapshot{t, values});
            return true;
        }
        if (snapshots_.back().values == values) {
            return false;
        }
        const double tol = 1e-15 * std::max(1.0, std::abs(t));
        if (std::abs(snapshots_.back().time - t) <= tol &&
            (baseIndex_ + snapshots_.size() > 1 || t <= snapshots_.back().time)) {
            snapshots_.back().values = values;
            return true;
        }
        snapshots_.push_back(Snapshot{t, values});
        return true;
    }

    /// Next future time > currentTime at which any lag cursor will advance.
    double nextKnotTime(double currentTime) const noexcept {
        if (snapshots_.size() <= 1 || lags_.empty()) {
            return std::numeric_limits<double>::infinity();
        }
        double earliest = std::numeric_limits<double>::infinity();
        const std::size_t totalCount = baseIndex_ + snapshots_.size();
        for (std::size_t i = 0; i < lags_.size(); ++i) {
            std::size_t nextGlobal = cursors_[i] + 1;
            while (nextGlobal < totalCount) {
                const double knot = safeDelayKnotTime(
                    snapshots_[nextGlobal - baseIndex_].time, lags_[i]);
                if (knot > currentTime) {
                    if (knot < earliest) {
                        earliest = knot;
                    }
                    break;
                }
                ++nextGlobal;
            }
        }
        return earliest;
    }

    /// Advance all lag cursors to `currentTime` and prune obsolete history.
    /// Returns true if at least one cursor moved.
    bool advanceTo(double currentTime) {
        if (snapshots_.size() <= 1 || lags_.empty()) {
            return false;
        }
        bool moved = false;
        const std::size_t totalCount = baseIndex_ + snapshots_.size();
        const double tol = 1e-15 * std::max(1.0, std::abs(currentTime));
        for (std::size_t i = 0; i < lags_.size(); ++i) {
            while (cursors_[i] + 1 < totalCount) {
                const double nextSnapTime =
                    snapshots_[(cursors_[i] + 1) - baseIndex_].time;
                const double knot = safeDelayKnotTime(nextSnapTime, lags_[i]);
                if (knot <= currentTime + tol) {
                    ++cursors_[i];
                    moved = true;
                } else {
                    break;
                }
            }
        }
        prune();
        return moved;
    }

    /// O(1) lookup of tracked observable values at `currentTime - lags_[lagIndex]`.
    const std::vector<double>& valuesAtLagIndex(std::size_t lagIndex) const {
        const std::size_t localIdx = cursors_[lagIndex] - baseIndex_;
        return snapshots_[localIdx].values;
    }

    /// Piecewise-constant lookup at an arbitrary query time `tQuery`.
    /// Pre-history (`tQuery <= snapshots_.front().time`) clamps to initial state.
    const std::vector<double>& valuesAtTime(double queryTime) const {
        if (snapshots_.size() <= 1 || queryTime <= snapshots_.front().time) {
            return snapshots_.front().values;
        }
        const double tol = 1e-15 * std::max(1.0, std::abs(queryTime));
        auto it = std::upper_bound(
            snapshots_.begin(), snapshots_.end(), queryTime + tol,
            [](double t, const Snapshot& s) { return t < s.time; });
        if (it == snapshots_.begin()) {
            return snapshots_.front().values;
        }
        return std::prev(it)->values;
    }

private:
    void prune() {
        if (cursors_.empty() || snapshots_.size() <= 1) return;
        const std::size_t minCursor =
            *std::min_element(cursors_.begin(), cursors_.end());
        // Keep one snapshot behind minCursor only if needed; here minCursor
        // itself is the oldest snapshot any lag can ever read again.
        while (baseIndex_ < minCursor && snapshots_.size() > 1) {
            snapshots_.pop_front();
            ++baseIndex_;
        }
    }

    std::size_t numTracked_ = 0;
    std::vector<double> lags_;
    std::deque<Snapshot> snapshots_;
    std::size_t baseIndex_ = 0;
    std::vector<std::size_t> cursors_;
};

/// Min-heap of pending delayed reaction completions ordered by
/// `(completionTime, sequenceId)` for deterministic FIFO tie-breaking.
template <typename Payload>
class PendingCompletionQueue {
public:
    struct Entry {
        double completionTime = 0.0;
        std::uint64_t sequenceId = 0;
        Payload payload;
    };

    void push(double completionTime, Payload payload) {
        heap_.push(Entry{completionTime, nextSequence_++, std::move(payload)});
    }

    bool empty() const noexcept { return heap_.empty(); }
    std::size_t size() const noexcept { return heap_.size(); }

    double nextTime() const noexcept {
        return heap_.empty() ? std::numeric_limits<double>::infinity()
                             : heap_.top().completionTime;
    }

    const Entry& top() const { return heap_.top(); }

    Entry pop() {
        Entry e = std::move(const_cast<Entry&>(heap_.top()));
        heap_.pop();
        return e;
    }

    void clear() {
        heap_ = Heap{};
        nextSequence_ = 0;
    }

private:
    struct GreaterEntry {
        bool operator()(const Entry& a, const Entry& b) const noexcept {
            if (a.completionTime != b.completionTime) {
                return a.completionTime > b.completionTime;
            }
            return a.sequenceId > b.sequenceId;
        }
    };

    using Heap = std::priority_queue<Entry, std::vector<Entry>, GreaterEntry>;
    Heap heap_;
    std::uint64_t nextSequence_ = 0;
};

}  // namespace bng::compile
