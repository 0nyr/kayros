// Search-only FIFO clipping regressions, built by kayros_cpp_tests.
#include "preprocess/fifo_prefix.h"
#include <limits>
#include <stdexcept>
using namespace solver::fifo_prefix;
using goc::LinearFunction;
using goc::StepExactArithmeticScope;

static void check(bool ok, const char* message)
{
    if (!ok) throw std::runtime_error(message);
}

static void check_reverse(const PWLFunction& tau)
{
    const json stored = tau;
    const auto read = stored.get<PWLFunction>();
    const auto arr = read + PWLFunction::IdentityFunction(read.Domain());
    const auto reverse = arr.Inverse().FlipTime(4).FlipValue(4);
    check(!reverse.Inverse().Empty(), "reverse departure after travel-time roundtrip");
}

static void check_rounded_joins()
{
    json instance;
    instance["end_depot"] = 4;
    instance["mamut_raw"]["atfs"] = json::array({json::array({1, 0, {0., 1., 1.5, 2.}, {1., 2., 2., 3.}})});
    const Interval tail(0, 2), head(2, 4);
    const auto id = PWLFunction::IdentityFunction(tail);
    PWLFunction tau;
    tau.AddPiece(LinearFunction({0, 1}, {1, 1}));
    tau.AddPiece(LinearFunction({1, 1}, {1.5, .5}));
    tau.AddPiece(LinearFunction({1.5, .5}, {2, 1}));

    // RC106, a plateau rounded one ULP below the preceding right endpoint.
    // The forward domain is contiguous, but the reverse pieces overlap.
    const double low = std::nextafter(3., 2.);
    PWLFunction arr;
    arr.AddPiece(LinearFunction({0, 2}, {1, 3}));
    arr.AddPiece(LinearFunction({1, low}, {1.5, low}));
    arr.AddPiece(LinearFunction({1.5, 3}, {2, 4}));
    check(decreasing_knots(arr), "decreasing right endpoints");
    bool refused = false;
    try { (void)arr.Inverse().FlipTime(4).FlipValue(4).Inverse(); }
    catch (const goc::BareJumpError&) { refused = true; }
    check(refused, "unrepaired reverse overlap");
    const auto fixed = repair(instance, 1, 4, 3, tail, head, tau, arr, arr, 1.);
    check(fixed && valid(*fixed, tail, head), "repair reverse overlap");
    check_reverse(*fixed);
    PWLFunction split;
    split.AddPiece(LinearFunction({0, 2}, {1, 3}));
    split.AddPiece(LinearFunction({std::nextafter(1., 2.), 3}, {1.5, 3}));
    const auto full = repair(instance, 1, 4, 2, tail, {2, 3}, tau, arr, split, 1.);
    check(full && valid(*full, {0, 1.5}, {2, 3}), "retain full feasible plateau after clipped gap");
    check(roundtrip(*full).Value(1.5) == 3, "service at last feasible departure");
    const auto rebuilt = *fixed + id;
    check(rebuilt.Value(1.) == 3 && rebuilt.Value(1.5) == 3, "preserve serviced plateau");
    check(!decreasing_knots(rebuilt), "plateau allowed");

    // A downward join earlier in the prefix survives clipping at the close.
    // The right endpoints remain ordered, unlike the reverse-overlap case.
    auto& arc = instance["mamut_raw"]["atfs"][0];
    arc[2] = {0., .5, 1., 2.};
    arc[3] = {1., 1.75, 2., 4.};
    const Interval window(2, 3);
    PWLFunction prefix;
    prefix.AddPiece(LinearFunction({0, 2}, {.5, 2.75}));
    prefix.AddPiece(LinearFunction({.5, std::nextafter(2.75, 2.)}, {1, 3}));
    check(!decreasing_knots(prefix), "downward join with ordered right endpoints");
    check(!valid(prefix - id, {0, 1}, window), "downward join survives serialization");
    auto before = prefix;
    before.AddPiece(LinearFunction({1, 3}, {2, 5}));
    auto clipped = prefix;
    const auto hi = std::nextafter(1., 2.);
    clipped.AddPiece(LinearFunction({hi, 3}, {hi, 3}));
    const auto raw = before - id;
    const auto repaired = repair(instance, 1, 4, 2, tail, window, raw, before, clipped, 1.);
    check(repaired && valid(*repaired, {0, 1}, window), "downward join preceding gap");
    check_reverse(*repaired);
    check((*repaired + id).Value(.5) == 2.75, "preserve intermediate knot");

    arc[3] = {1., std::nextafter(2., 3.), 2., 4.};
    check(!repair(instance, 1, 4, 2, tail, window, raw, before, clipped, 1.), "one-ULP raw decrease");
    arc[3] = {1., 1.75, 2., 4.};
    arc[2] = {0., 1., 1., 2.};
    check(!repair(instance, 1, 4, 2, tail, window, raw, before, clipped, 1.), "raw step");
}

int main()
{
    StepExactArithmeticScope continuous(false);
    check_rounded_joins();

    // Arrival 1 + 2t, opening 2, service 1. The departure window cuts
    // both ends of a single raw segment and waiting ends at t = 1/2.
    const auto waited = rebuild({0, 2}, {1, 5}, {.25, 1.5}, {3, 5}, 1.);
    check(waited && valid(*waited, {.25, 1.5}, {3, 5}), "interior window");
    const auto served = roundtrip(*waited);
    check(served.Value(.25) == 3 && served.Value(.5) == 3 &&
          served.Value(1) == 4 && served.Value(1.5) == 5, "waiting breakpoint and service");
    check(!cutoff({}, {}, 0), "empty knots");
    check(!cutoff({0, 1}, {1}, 1), "different knot counts");
    check(!cutoff({0, 1}, {1, std::numeric_limits<double>::quiet_NaN()}, 1), "invalid last knot");
    check(!cutoff({0, 1}, {1, 2}, std::numeric_limits<double>::infinity()), "invalid close");
    const double hi = std::nextafter(1., 2.);
    check(cutoff({0, 1}, {1, 6}, 2) == std::nextafter(0.2, 0.), "round 1/5 down");
    check(cutoff({0, 1}, {1, 4}, 2) == 1./3., "retain a downward rounded 1/3");
    check(cutoff({-1, 0}, {1, 4}, 2) == std::nextafter(-2./3., -1.), "negative crossing");
    check(cutoff({0, 1, 2, 3}, {1, 3, 3, 4}, 3) == 2, "last feasible plateau point");
    check(cutoff({0, 1}, {1, 2}, 2) == 1, "full prefix");
    check(cutoff({0, 1}, {1, 2}, 1) == 0, "singleton prefix");
    check(!cutoff({0, 1}, {1, 2}, 0), "empty prefix");
    check(!cutoff({0, 0}, {1, 2}, 2), "step");
    check(!cutoff({0, 1}, {2, 1}, 2), "non-FIFO");
    check(cutoff({1323.9992274980686, 1323.9992274980689},
                 {1839.9999999999998, 1840.0000000000002}, 1840) == 1323.9992274980686, "Dabia R104");
    check(cutoff({465.4, 465.40000000000003}, {494.99999999999994, 495.00000000000006}, 495)
          == 465.4, "Vu A4");

    // RC108 shape: an upward rounding on the incoming piece, followed by
    // a downward join at the close and a disconnected point after clipping.
    json instance;
    instance["end_depot"] = 4;
    instance["mamut_raw"]["atfs"] = json::array({json::array({1, 0, {0., 1., 2.}, {1., 2., 4.}})});
    const Interval tail(0, 2), head(1, 3);
    const auto tau = PWLFunction::ConstantFunction(1, tail);
    PWLFunction before;
    before.AddPiece(LinearFunction({0, 2}, {1, std::nextafter(3., 4.)}));
    before.AddPiece(LinearFunction({1, 3}, {2, 5}));
    PWLFunction clipped;
    clipped.AddPiece(LinearFunction({0, 2}, {1, 3}));
    clipped.AddPiece(LinearFunction({hi, 3}, {hi, 3}));
    const auto fix = repair(instance, 1, 4, 2, tail, head, tau, before, clipped);
    check(fix && valid(*fix, {0, 1}, head), "depot return, service, one-ULP gap");
    check(fix->Domain().right == 1, "no extension over gap");
    check(!repair(instance, 1, 2, 2, tail, head, tau, before, clipped), "wrong raw arc");
    check(!repair(instance, 1, 4, 2, tail, head, tau, before, before), "no gap");
    check(!repair(instance, 1, 4, 2, tail, head, clipped, before, clipped), "original gap");
    check(!repair(instance, 1, 4, 2, tail, head, tau, clipped, clipped), "preexisting arrival gap");
    {
        StepExactArithmeticScope step(true);
        check(!repair(instance, 1, 4, 2, tail, head, tau, before, clipped), "step arithmetic unchanged");
    }
    const auto point = repair(instance, 1, 4, 1, tail, {1, 2}, tau, before, clipped);
    check(point && point->Domain().right == 0, "remaining singleton");
    check(!repair(instance, 1, 4, 0, tail, head, tau, before, clipped), "empty repair");
    check(!valid(tau, tail, {1, std::nextafter(3., 2.)}), "reconstructed endpoint overshoot");
    PWLFunction downward;
    downward.AddPiece(LinearFunction({0, 2}, {1, 2}));
    downward.AddPiece(LinearFunction({1, 1}, {2, 1}));
    check(!valid(downward, tail, {1, 4}), "reconstructed downward join");
    bool refused = false;
    try { (void)clipped.Inverse(); }
    catch (const goc::BareJumpError&) { refused = true; }
    check(refused, "strict inverse");
}
