// Verifier of a ledger record (ledger.h).
// It builds a new ledger from the header of the record and replays every offer,
// branch and close with its stored arguments, recomputing every exact pass and
// every bound. It links the exact library only (exact pass, ledger, the exact
// header of MAMUT-routing-lib and GMP), nothing of the search and no LP backend.
//
// Usage is kayros_ledger_verify RECORD. The program prints "certified U=<exact
// fraction>" and exits 0 iff the replay certifies, else it prints "not certified"
// with the reason and exits 1 (2 on a usage error). Once the header is read, the
// last 2 lines are "backward_bound=<0 or 2>", the value of Options.backward_bound
// that every split pass of the replay used (Ledger::backward_bound, ledger.h),
// and "profile=td-binary64-exact-v1", the profile under which the ledger reads
// the instance (kayros::exact::profile, ledger.h).
#include "exact/ledger.h"

#include <fstream>
#include <iostream>

int main(int argc, char **argv) {
    if (argc != 2) {
        std::cerr << "usage: kayros_ledger_verify RECORD\n";
        return 2;
    }
    std::ifstream in(argv[1]);
    if (!in) {
        std::cout << "not certified: cannot open " << argv[1] << '\n';
        return 1;
    }
    const kayros::exact::Replay r = kayros::exact::replay(in);
    if (!r.certified) {
        std::cout << "not certified: " << r.message << " (" << r.operations << " operations read)\n";
        if (r.backward_bound) std::cout << "backward_bound=" << *r.backward_bound << '\n' << "profile=" << kayros::exact::profile << '\n';
        return 1;
    }
    std::cout << "certified U=" << r.U->get_str() << " operations=" << r.operations << " routes=" << r.incumbent.size() << '\n';
    for (const auto &route : r.incumbent) {
        std::cout << "route";
        for (int v : route) std::cout << ' ' << v;
        std::cout << '\n';
    }
    if (r.backward_bound) std::cout << "backward_bound=" << *r.backward_bound << '\n' << "profile=" << kayros::exact::profile << '\n';
    return 0;
}
