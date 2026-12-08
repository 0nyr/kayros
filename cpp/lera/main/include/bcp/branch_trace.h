#pragma once

#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace solver
{
// An opt-in diagnostic of the first branching decision of a process. When the
// environment variable KAYROS_FIRST_BRANCH_TRACE holds a file path, the first
// node that branches in the process writes 2 JSON lines to that file (later
// solves in the same process write nothing). The first, before the
// probes, holds the master values in valuation order and the strong-branching
// candidates computed from arc flows summed in variable order (the 1.7.0
// rule, NOTICE.md item 12) and in valuation order (the earlier rule). The
// second holds the selected arc and its estimate. The file must not exist (it is created
// exclusively) and is flushed before any strong-branching probe. When the file
// cannot be created, 1 line on the standard error says so and the solve goes
// on without a trace, so the diagnostic cannot stop a solve. Without the
// variable this does no IO.
class FirstBranchTrace
{
public:
    FirstBranchTrace()
    {
        static std::atomic_flag claimed = ATOMIC_FLAG_INIT;
        const char* path = std::getenv("KAYROS_FIRST_BRANCH_TRACE");
        if (path == nullptr || *path == '\0' || claimed.test_and_set()) return;
        stream_ = std::fopen(path, "wx");
        if (stream_ == nullptr) std::fprintf(stderr, "kayros: first-branch trace not written, cannot exclusively create %s\n", path);
    }

    ~FirstBranchTrace() { if (stream_) std::fclose(stream_); }
    FirstBranchTrace(const FirstBranchTrace&) = delete;
    FirstBranchTrace& operator=(const FirstBranchTrace&) = delete;
    explicit operator bool() const { return stream_ != nullptr; }

    template<class Arcs, class Matrix, class Valuation>
    void Begin(int node, double bound, const Arcs& canonical, const Matrix& x,
               const Arcs& legacy, const Matrix& raw_x, const Valuation& raw)
    {
        std::fprintf(stream_, "{\"event\":\"first_branch_begin\",\"node\":%d,\"bound\":", node);
        Number(bound);
        std::fprintf(stream_, ",\"raw_valuation_order\":[");
        bool comma = false;
        for (const auto& item : raw)
        {
            if (comma) std::fprintf(stream_, ",");
            comma = true;
            std::fprintf(stream_, "[%d,", item.first.Index());
            Number(item.second);
            std::fprintf(stream_, "]");
        }
        std::fprintf(stream_, "],\"canonical_candidates\":[");
        Candidates(canonical, x);
        std::fprintf(stream_, "],\"legacy_order_candidates\":[");
        Candidates(legacy, raw_x);
        std::fprintf(stream_, "]}\n");
        std::fflush(stream_);
    }

    void Finish(int tail, int head, double estimate)
    {
        if (!stream_) return;
        std::fprintf(stream_, "{\"event\":\"first_branch_selected\",\"tail\":%d,\"head\":%d,\"estimate\":", tail, head);
        Number(estimate);
        std::fprintf(stream_, "}\n");
        std::fflush(stream_);
    }

private:
    void Number(double value)
    {
        if (std::isfinite(value)) std::fprintf(stream_, "%.17g", value);
        else std::fprintf(stream_, "null");
    }

    template<class Arcs, class Matrix>
    void Candidates(const Arcs& arcs, const Matrix& x)
    {
        bool comma = false;
        for (const auto& arc : arcs)
        {
            if (comma) std::fprintf(stream_, ",");
            comma = true;
            std::fprintf(stream_, "{\"tail\":%d,\"head\":%d,\"fraction\":", arc.tail, arc.head);
            Number(x[arc.tail][arc.head]);
            std::fprintf(stream_, ",\"distance_from_half\":");
            Number(std::fabs(0.5 - x[arc.tail][arc.head]));
            std::fprintf(stream_, "}");
        }
    }

    std::FILE* stream_ = nullptr;
};
} // namespace solver
