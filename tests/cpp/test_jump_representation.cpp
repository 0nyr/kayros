// Unit tests of the representation of value jumps (NOTICE.md item 18, 1.8.0).
//
// A value jump of an arrival function is carried either by a JUMP vertical piece or by a bare jump, i.e. two consecutive pieces that share an abscissa and differ in value there. Both denote the same left-continuous function. Before 1.8.0, PWLFunction::Inverse joined the lower point of a bare jump to the right end of the next piece by a chord, the JSON form of a vertical piece was a single point, and PWLFunction::Compose gave an image to a JUMP vertical of the inner function that lies outside the domain of the outer one.
//
// CMake target kayros_test_jump_representation, part of kayros_cpp_tests.

#include <cmath>
#include <future>
#include <iostream>
#include <string>

#include "goc/goc.h"
#include "goc/base/memory_monitor.h"
#include "goc/linear_programming/solver/ablation_settings.h"

using namespace std;
using namespace goc;

namespace
{
int failures = 0;

void require(bool condition, const string& what)
{
	if (condition) return;
	cout << "FAIL: " << what << endl;
	++failures;
}

bool close_to(double a, double b) { return fabs(a - b) <= 1e-9; }

// Arrival function with a jump of 5 at abscissa 10: slope 1 from (0, 100) to (10, 110), then slope 1 from (10, 115) to (20, 125).
PWLFunction arrival(bool with_vertical)
{
	PWLFunction f;
	f.AddPiece(LinearFunction({0.0, 100.0}, {10.0, 110.0}));
	if (with_vertical) f.AddPiece(LinearFunction({10.0, 110.0}, {10.0, 115.0}));
	f.AddPiece(LinearFunction({10.0, 115.0}, {20.0, 125.0}));
	return f;
}

template <class F> bool throws_bare_jump(F&& call, double abscissa)
{
	try { call(); }
	catch (const BareJumpError& e) { return close_to(e.abscissa, abscissa); }
	return false;
}

void test_inverse_of_a_bare_upward_jump()
{
	StepExactArithmeticScope step(true);
	for (bool with_vertical : {false, true})
	{
		const string form = with_vertical ? "vertical form" : "bare form";
		PWLFunction dep = arrival(with_vertical).Inverse();
		require(close_to(dep.Domain().left, 100.0) && close_to(dep.Domain().right, 125.0), form + ": domain of the inverse is [100, 125]");
		// Latest departure that arrives by t: t - 100 up to 110, then 10 on the whole jump [110, 115], then t - 105.
		const double expected[][2] = {{100.0, 0.0}, {105.0, 5.0}, {110.0, 10.0}, {111.0, 10.0}, {112.5, 10.0}, {115.0, 10.0}, {116.0, 11.0}, {120.0, 15.0}, {125.0, 20.0}};
		for (auto& e : expected)
			require(close_to(dep.Value(e[0]), e[1]), form + ": inverse at " + to_string(e[0]) + " is " + to_string(dep.Value(e[0])) + ", expected " + to_string(e[1]));
		for (auto& p : dep.Pieces())
			if (!p.is_vertical()) require(close_to(p.slope, 0.0) || close_to(p.slope, 1.0), form + ": a piece of the inverse has slope " + to_string(p.slope));
	}
}

void test_positive_width_before_inversion()
{
    const double d = 0x1p-21;
    const vector<double> x = {0, 1, 1 + d, 3, 8};
    const vector<double> y = {1, 2, 4 + d, 4 + 16*d, 9};
    nlohmann::json travel = nlohmann::json::array();
    for (size_t i = 1; i < x.size(); ++i)
        travel.push_back({{x[i-1], y[i-1] - x[i-1]}, {x[i], y[i] - x[i]}});

    for (bool with_steps : {false, true})
    {
        StepExactArithmeticScope arithmetic(with_steps);
        const auto tau = travel.get<PWLFunction>();
        const auto arr = tau + PWLFunction::IdentityFunction(tau.Domain());
        require(arr.PieceCount() == 4, "arrival retains all four affine pieces");
        if (arr.PieceCount() == 4)
        {
            const auto& narrow = arr.Piece(1);
            require(!narrow.is_vertical() && narrow.domain.left == 1 && narrow.domain.right == 1 + d,
                    "distinct binary64 abscissas delimit a positive-width arrival piece");
        }
        double mid = 1 + d/2, value;
        require(arr.Value(mid) == 3 + d/2 && arr.TryValue(mid, &value) && value == 3 + d/2,
                "the narrow segment owns its interior");
        require(arr.MinValueAt(mid) == 3 + d/2 && arr.PieceIncluding(mid) == 1,
                "the neighbouring piece cannot supply a duration from outside its domain");
        require(arr.Value(1 + d) == 4 + d, "the arrival attains the upper endpoint of the narrow piece");
        require(close_to(arr.Inverse().Value(4 + 8*d), (29 + 8*d)/15),
                "arrival inverse on the shallow segment agrees with interpolation");

        const auto upper = Max(3.0, arr);
        const auto lower = Min(3.0, arr);
        // The crossing is less than EPS from both ends of this piece.
        for (double t : {1+d/4, mid, 1+3*d/4})
        {
            require(close_to(upper.Value(t), std::max(3.0, arr.Value(t))),
                    "a waiting threshold switches inside the narrow arrival piece");
            require(close_to(lower.Value(t), std::min(3.0, arr.Value(t))),
                    "the lower envelope also preserves the interior switch");
        }
        const double wider = 0x1p-19;
        const PWLFunction wider_arr({0, 1, 1+wider, 3}, {1, 2, 4+wider, 5});
        require(close_to(Max(wider_arr, 3).Value(1+wider/2), 3+wider/2),
                "a segment wider than EPS can switch within EPS of both ends");
        const PWLFunction ramp({0, 2}, {1, 1 + 2*0x1p20});
        const auto near_start = Max(ramp, 1.5);
        require(near_start.Value(0x1p-22) == 1.5 && near_start.Value(0x1p-20) == 2,
                "a switch near the endpoint of a wide interval preserves both branches");
        const auto near_end = Min(ramp, 1 + 2*0x1p20 - 0.5);
        require(near_end.Value(2 - 0x1p-22) == 1 + 2*0x1p20 - 0.5,
                "a switch near the right endpoint retains the final branch");

        const auto plateau = PWLFunction::ConstantFunction(mid, {0, 2});
        require(arr.Compose(plateau).Value(1) == 3 + d/2,
                "a constant inner function selects the covering affine piece");

        const double left = 1 - d;
        const PWLFunction tail({0, left, 1}, {1, 2 - left, 3});
        const auto id = PWLFunction::IdentityFunction(tail.Domain());
        for (const auto& sum : {tail + id, id + tail})
            require(sum.Domain().right == 1 && sum.Value(1) == 4 && sum.Value(1-d/2) == 3,
                    "addition visits a narrow final piece in either operand");
        require((tail * 2.0).Domain().right == 1 && (tail * 2.0).Value(1) == 6,
                "scalar multiplication retains the narrow final piece");

        // The global slope/intercept formula for this travel-time segment
        // rounds the ordinate at 1 from 2 to 0. Both input endpoints are binary64.
        const double next = std::nextafter(1.0, 2.0);
        const PWLFunction steep({0, 1, next, 3}, {2, 2, 8, 7});
        const auto steep_arr = steep + PWLFunction::IdentityFunction(steep.Domain());
        require(steep.Value(1) == 2 && steep.Value(next) == 8,
                "adjacent-double travel-time endpoints retain their stored ordinates");
        require(steep_arr.Value(1) == 3 && steep_arr.Value(next) == 9
                && steep_arr.Inverse().Value(3) == 1 && steep_arr.Inverse().Value(9) == next,
                "the adjacent-double arrival and inverse retain both endpoints");

        // A wide-enough segment can have the same cancellation at a larger
        // clock origin. Its stored ordinates are exactly representable.
        const double origin = 49152, width = 0x1p-19, offset = 1.0/64;
        const LinearFunction shifted({origin, offset}, {origin + width, 16384 + offset});
        require(shifted.Value(origin) == offset && shifted.Value(origin + width) == 16384 + offset
                && shifted.Value(origin + width/2) == 8192 + offset,
                "a large clock origin cannot erase a representable endpoint offset");

        const double ulp = 0x1p-52, constant = 1.75 + ulp;
        const LinearFunction flat({1, constant}, {1 + 8*ulp, constant});
        require(flat.Value(1 + 3*ulp) == constant,
                "every interior ordinate of a narrow plateau equals its singleton image");

        const auto jumped = arrival(true);
        const double right = std::nextafter(10.0, 11.0);
        require(jumped.Value(10) == 110 && jumped.TryValue(right, &value) && value == 115
                && jumped.MinValueAt(right) == 115,
                "only the jump abscissa takes its attained value");

        PWLFunction gap;
        gap.AddPiece(LinearFunction({0, 0}, {1, 1}));
        gap.AddPiece(LinearFunction({1 + d, 1 + d}, {2, 2}));
        require(throws_bare_jump([&] { gap.Inverse(); }, 1 + d),
                "a gap between collinear pieces cannot be bridged during inversion");
        PWLFunction overlap;
        overlap.AddPiece(LinearFunction({0, 0}, {1, 1}));
        overlap.AddPiece(LinearFunction({1 - d, 1 - d}, {2, 2}));
        require(throws_bare_jump([&] { overlap.Inverse(); }, 1 - d),
                "overlapping domains cannot be silently joined during inversion");
    }
}

void test_shallow_affine_image_restriction()
{
    const double low = 2048, mid = low + 0x1p-13, high = low + 0x1p-12;
    const LinearFunction rising({0, low}, {1024, high}), falling({0, high}, {1024, low});
    const auto up = rising.RestrictImage({low, mid});
    const auto down = falling.RestrictImage({low, mid});
    require(rising.PreValue(mid) == 512 && up.domain.left == 0 && up.domain.right == 512
            && up.Value(512) == mid, "a shallow rising piece clips at its inverse ordinate");
    require(falling.PreValue(mid) == 512 && down.domain.left == 512 && down.domain.right == 1024
            && down.Value(512) == mid, "a shallow falling piece clips at its inverse ordinate");
    require(LinearFunction({0, low}, {1024, low}).PreValue(low) == 1024,
            "a genuine plateau keeps its latest preimage");
    const PWLFunction function({rising});
    require(function.PreValue(std::nextafter(low, 0.0)) == 1024,
            "a lookup within epsilon outside the image keeps its historical fallback");
}

void test_inverse_refuses_what_it_cannot_invert()
{
	{
		StepExactArithmeticScope step(true);
		PWLFunction down;
		down.AddPiece(LinearFunction({0.0, 100.0}, {10.0, 110.0}));
		down.AddPiece(LinearFunction({10.0, 105.0}, {20.0, 115.0}));
		require(throws_bare_jump([&] { down.Inverse(); }, 10.0), "a downward bare jump is refused on a step-carrying solve");
		PWLFunction hole;
		hole.AddPiece(LinearFunction({0.0, 100.0}, {10.0, 110.0}));
		hole.AddPiece(LinearFunction({12.0, 112.0}, {20.0, 120.0}));
		require(throws_bare_jump([&] { hole.Inverse(); }, 12.0), "a domain gap is refused on a step-carrying solve");
	}
	{
		StepExactArithmeticScope jump_free(false);
		// A jump-free solve keeps the historical arithmetic whatever the gap: no error, and the two pieces of the inverse of 1.7.1.
		PWLFunction dep = arrival(false).Inverse();
		require(dep.PieceCount() == 2 && close_to(dep.Value(100.0), 0.0) && close_to(dep.Value(110.0), 10.0) && close_to(dep.Value(125.0), 20.0),
			"a jump-free solve inverts as before");
		PWLFunction continuous;
		continuous.AddPiece(LinearFunction({0.0, 100.0}, {10.0, 110.0}));
		continuous.AddPiece(LinearFunction({10.0, 110.0}, {20.0, 130.0}));
		PWLFunction inv = continuous.Inverse();
		require(inv.PieceCount() == 2 && close_to(inv.Value(120.0), 15.0), "a continuous function is inverted as before");
	}
}

void test_json_round_trip_keeps_verticals()
{
	const LinearFunction jump({10.0, 110.0}, {10.0, 115.0});
	nlohmann::json j = jump;
	require(j.size() == 2, "a JUMP vertical is written as 2 points");
	LinearFunction back = j;
	require(back.is_jump_vertical() && close_to(back.Value(10.0), 110.0) && close_to(back.image.left, 110.0) && close_to(back.image.right, 115.0),
		"a JUMP vertical survives the JSON round trip with its attained value and its span");

	const LinearFunction choice = LinearFunction({10.0, 115.0}, {10.0, 110.0}).as_choice_vertical();
	nlohmann::json jc = choice;
	LinearFunction back_choice = jc;
	require(jc.size() == 3 && back_choice.is_choice_vertical() && close_to(back_choice.Value(10.0), choice.Value(10.0))
		&& close_to(back_choice.image.left, 110.0) && close_to(back_choice.image.right, 115.0), "a CHOICE vertical survives the JSON round trip with its kind");

	const LinearFunction plain({0.0, 100.0}, {10.0, 110.0});
	nlohmann::json jp = plain;
	LinearFunction back_plain = jp;
	require(jp.size() == 2 && !back_plain.is_vertical() && back_plain.slope == plain.slope && back_plain.intercept == plain.intercept, "an ordinary piece is written and read as before");

	StepExactArithmeticScope step(true);
	nlohmann::json jf = arrival(true);
	PWLFunction f = jf;
	require(f.PieceCount() == 3 && f.Piece(1).is_jump_vertical(), "a function keeps its JUMP vertical through JSON");
	require(close_to(f.Inverse().Value(112.5), 10.0), "the inverse of the round-tripped function has the plateau");
}

void test_compose_drops_a_jump_outside_the_outer_domain()
{
	StepExactArithmeticScope step(true);
	PWLFunction outer; // defined on [0, 100]
	outer.AddPiece(LinearFunction({0.0, 1.0}, {100.0, 101.0}));
	PWLFunction inner; // reaches 100 at abscissa 5, jumps to 120 there, then jumps again at 8 from 123 to 130
	inner.AddPiece(LinearFunction({0.0, 90.0}, {5.0, 100.0}));
	inner.AddPiece(LinearFunction({5.0, 100.0}, {5.0, 120.0}));
	inner.AddPiece(LinearFunction({5.0, 120.0}, {8.0, 123.0}));
	inner.AddPiece(LinearFunction({8.0, 123.0}, {8.0, 130.0}));
	inner.AddPiece(LinearFunction({8.0, 130.0}, {10.0, 132.0}));
	PWLFunction fog = outer.Compose(inner);
	require(!fog.Empty() && close_to(fog.Domain().left, 0.0) && close_to(fog.Domain().right, 5.0), "the composition is defined on [0, 5] only");
	require(close_to(fog.Value(5.0), 101.0), "the composition attains outer(100) at abscissa 5");
}
} // namespace

int main()
{
    {
        StepExactArithmeticScope arithmetic(false);
        MemoryMonitor memory(12345);
        BackendSettingsScope settings;
        ablation_backend_settings()["solver"] = "outer";
        require(std::async(std::launch::async, [] {
            return step_exact_arithmetic() && MemoryMonitor::LimitBytes() == 0
                && ablation_backend_settings().empty();
        }).get(), "another thread has independent arithmetic, memory and LP settings");
        {
            StepExactArithmeticScope nested_arithmetic(true);
            MemoryMonitor nested_memory(54321);
            BackendSettingsScope nested_settings;
            require(step_exact_arithmetic() && MemoryMonitor::LimitBytes() == 54321
                    && ablation_backend_settings().empty(), "a nested solve selects its own settings");
            ablation_backend_settings()["solver"] = "inner";
        }
        require(!step_exact_arithmetic() && MemoryMonitor::LimitBytes() == 12345
                && ablation_backend_settings()["solver"] == "outer", "the outer solve resumes with all its settings");
    }
	test_inverse_of_a_bare_upward_jump();
	test_positive_width_before_inversion();
	test_shallow_affine_image_restriction();
	test_inverse_refuses_what_it_cannot_invert();
	test_json_round_trip_keeps_verticals();
	test_compose_drops_a_jump_outside_the_outer_domain();
	cout << (failures == 0 ? "PASS" : "FAIL") << endl;
	return failures == 0 ? 0 : 1;
}
