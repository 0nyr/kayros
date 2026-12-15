// Search-only FIFO clipping regressions, built by kayros_cpp_tests.
#include "preprocess/fifo_prefix.h"
#include <stdexcept>
using namespace solver::fifo_prefix;
using goc::LinearFunction;
using goc::StepExactArithmeticScope;

static void check(bool ok, const char* message)
{
    if (!ok) throw std::runtime_error(message);
}

int main()
{
    StepExactArithmeticScope continuous(false);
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
