// Unit tests of the representation of value jumps (NOTICE.md item 18, 1.8.0).
//
// A value jump of an arrival function is carried either by a JUMP vertical piece or by a bare jump, i.e. two consecutive pieces that share an abscissa and differ in value there. Both denote the same left-continuous function. Before 1.8.0, PWLFunction::Inverse joined the lower point of a bare jump to the right end of the next piece by a chord, the JSON form of a vertical piece was a single point, and PWLFunction::Compose gave an image to a JUMP vertical of the inner function that lies outside the domain of the outer one.
//
// CMake target kayros_test_jump_representation, part of kayros_cpp_tests.

#include <cmath>
#include <iostream>
#include <string>

#include "goc/goc.h"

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

void check_at(const PWLFunction& f, double x, double expected, const string& context)
{
	double value = 0;
	require(close_to(f.Value(x), expected), context + " Value");
	require(f.TryValue(x, &value) && close_to(value, expected), context + " TryValue");
	require(close_to(f.MinValueAt(x), expected), context + " MinValueAt");
	const auto composed = f.Compose(PWLFunction::ConstantFunction(x, {0, 2}));
	require(!composed.Empty() && close_to(composed.Value(1), expected), context + " constant composition");
}

void test_adjacent_values_and_small_jumps()
{
	StepExactArithmeticScope step(true);
	const double d = 0x1p-21;
	for (bool explicit_jump : {false, true}) {
		const auto f = arrival(explicit_jump);
		check_at(f, 10 - d, 110 - d, "immediately before a jump");
		check_at(f, 10, 110, "at the attained jump endpoint");
		check_at(f, 10 + d, 115 + d, "immediately after a jump");
		if (explicit_jump) {
			require(close_to(f.PreValue(115 - d), 10), "the vertical covers the image immediately below its top");
			require(close_to(f.PreValue(110 - d), 10 - d), "the segment before a jump owns its image");
		}

		PWLFunction tiny;
		tiny.AddPiece(LinearFunction({0, 100}, {10, 110}));
		if (explicit_jump)
			tiny.AddPiece(LinearFunction({10, 110}, {10, 110 + d}));
		tiny.AddPiece(LinearFunction({10, 110 + d}, {20, 120 + d}));
		if (explicit_jump)
			require(tiny.PieceCount() == 3 && tiny.Piece(1).is_jump_vertical(), "a small jump remains vertical");
		check_at(tiny, 10, 110, "at a small jump");
		check_at(tiny, 10 + d, 110 + 2*d, "after a small jump");
		check_at(tiny.Inverse(), 110 + d/2, 10, "inside a small inverse plateau");
	}
	PWLFunction down;
	down.AddPiece(LinearFunction({0, 100}, {10, 110}));
	down.AddPiece(LinearFunction({10, 110 - d}, {20, 120 - d}));
	require(throws_bare_jump([&] { down.Inverse(); }, 10), "a small downward bare jump is refused");

	PWLFunction choice;
	choice.AddPiece(LinearFunction({10, 115}, {10, 110}).as_choice_vertical());
	double value = 0;
	require(choice.Value(10) == 115 && choice.TryValue(10, &value) && value == 115, "choice representative");
	require(choice.MinValueAt(10) == 110, "choice minimum");
	require(choice.Compose(PWLFunction::ConstantFunction(10, {0, 2})).Value(1) == 110, "choice minimum in composition");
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
		const auto& narrow = arr.Piece(1);
		require(!narrow.is_vertical() && narrow.domain.left == 1 && narrow.domain.right == 1 + d,
			"distinct binary64 abscissas delimit a positive-width arrival piece");
		check_at(arr, 1 + d/2, 3 + d/2, "the narrow segment interpolates its interior");
		require(close_to(arr.Inverse().Value(4 + 8*d), (29 + 8*d)/15),
			"arrival inverse on the shallow segment agrees with interpolation");
	}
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
		const double next = 10.0 + 0x1p-21;
		for (double jump : {0.0, 5.0}) {
			PWLFunction gap;
			gap.AddPiece(LinearFunction({0.0, 100.0}, {10.0, 110.0}));
			gap.AddPiece(LinearFunction({next, 100.0 + next + jump}, {20.0, 120.0 + jump}));
			require(throws_bare_jump([&] { gap.Inverse(); }, next), "a sub-EPS gap cannot be merged or bridged");
		}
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
	test_inverse_of_a_bare_upward_jump();
	test_positive_width_before_inversion();
	test_adjacent_values_and_small_jumps();
	test_inverse_refuses_what_it_cannot_invert();
	test_json_round_trip_keeps_verticals();
	test_compose_drops_a_jump_outside_the_outer_domain();
	cout << (failures == 0 ? "PASS" : "FAIL") << endl;
	return failures == 0 ? 0 : 1;
}
