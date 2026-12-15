//
// Created by Gonzalo Lera Romero.
// Grupo de Optimizacion Combinatoria (GOC).
// Departamento de Computacion - Universidad de Buenos Aires.
//

#include "goc/math/pwl_function.h"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <tuple>
#include <utility>

#include "goc/print/print_utils.h"
#include "goc/exception/exception_utils.h"
#include "goc/string/string_utils.h"
#include "goc/math/number_utils.h"

using namespace std;
using namespace nlohmann;

namespace goc
{

// M13.3 (kayros-added): see the contract in pwl_function.h. Defaults to the
// M13.0 exact tagged-vertical rules; the lera bridge scopes it per solve.
namespace
{
bool g_step_exact_arithmetic = true;
}

bool step_exact_arithmetic() { return g_step_exact_arithmetic; }

BareJumpError::BareJumpError(const std::string& what, double abscissa, double value_before, double value_after)
    : std::domain_error(what + " at abscissa " + std::to_string(abscissa) + " (value " + std::to_string(value_before)
        + " before, " + std::to_string(value_after) + " after)"),
      abscissa(abscissa), value_before(value_before), value_after(value_after) {}

void set_step_exact_arithmetic(bool on) { g_step_exact_arithmetic = on; }

PWLFunction PWLFunction::ConstantFunction(double a, Interval domain)
{
    PWLFunction f;
    f.AddPiece(LinearFunction(Point2D(domain.left, a), Point2D(domain.right, a)));
    return f;
}

PWLFunction PWLFunction::IdentityFunction(Interval domain)
{
    PWLFunction f;
    f.AddPiece(LinearFunction(Point2D(domain.left, domain.left), Point2D(domain.right, domain.right)));
    return f;
}

PWLFunction::PWLFunction()
{
    domain_ = image_ = {INFTY, -INFTY};
}

PWLFunction::PWLFunction(const std::vector<LinearFunction>& pieces) : PWLFunction()
{
    for (auto& p: pieces) AddPiece(p);
}

PWLFunction::PWLFunction(
    const vector<double>& breakpoints,
    const vector<double>& values
) {
    if (breakpoints.empty() || values.empty() || breakpoints.size() != values.size()) {
        throw invalid_argument("Breakpoints and values must be non-empty and of the same size.");
    }
    
    #ifndef NDEBUG
    // Check if breakpoints are sorted and unique
    for (size_t i = 1; i < breakpoints.size(); ++i) {
        if (breakpoints[i] <= breakpoints[i-1]) {
            throw invalid_argument("Breakpoints must be sorted and unique.");
        }
    }
    #endif

    pieces_.reserve(breakpoints.size() - 1);
    for (size_t i = 0; i < breakpoints.size() - 1; ++i)
    {
        double x_left = breakpoints[i];
        double x_right = breakpoints[i + 1];
        double y_left = values[i];
        double y_right = values[i + 1];
        
        AddPiece(LinearFunction(
            Point2D(x_left, y_left),
            Point2D(x_right, y_right)
        ));
    }

    #ifndef NDEBUG
    // Check if the function is normalized.
    if (!check_invariant()) {
        throw runtime_error("PWLFunction invariant violated after construction.");
    }
    #endif
}

void PWLFunction::AddPiece(const LinearFunction& piece)
{
    // If this piece is a continuation of the last piece, then we need to merge them into one piece to have the
    // function normalized.
    bool is_continuation_of_last_piece = false;
    // M5.9: never merge across a value jump. A vertical is a zero-width piece,
    // so the old IsPoint() clause let the FOLLOWING piece absorb it whenever
    // their values touched (true for reflected jumps, where the attained
    // endpoint is the one adjacent to the next piece), silently destroying the
    // jump and inflating the merged piece's image with the whole jump span.
    if (!pieces_.empty() && !pieces_.back().is_vertical() && !piece.is_vertical())
    {
        if (pieces_.back().domain.right == piece.domain.left)
        {
            double right_val = pieces_.back().Value(max(dom(pieces_.back())));
            double left_val = piece.Value(min(dom(piece)));
            const auto& previous = pieces_.back();
            is_continuation_of_last_piece = epsilon_equal(left_val, right_val)
                && (previous.domain.left == previous.domain.right || epsilon_equal(previous.slope, piece.slope));
        }
    }
    
    if (!is_continuation_of_last_piece)
    {
        // Add the new piece if it is not a continuation.
        pieces_.push_back(piece);
    }
    else
    {
        // Merge pieces to have the function normalized.
        pieces_.back().domain.right = piece.domain.right;
        pieces_.back().image.left = min(pieces_.back().image.left, piece.image.left);
        pieces_.back().image.right = max(pieces_.back().image.right, piece.image.right);
        pieces_.back().slope = piece.slope;
        pieces_.back().intercept = piece.intercept;
    }
    
    // Update domain and image.
    if (domain_.left == INFTY) domain_.left = piece.domain.left;
    domain_.right = piece.domain.right;
    image_.left = min(image_.left, piece.image.left);
    image_.right = max(image_.right, piece.image.right);
}

void PWLFunction::PopPiece()
{
    pieces_.pop_back();
    domain_ = Empty() ? Interval(INFTY, -INFTY) : Interval(domain_.left, pieces_.back().domain.right);
    UpdateImage();
}

bool PWLFunction::Empty() const
{
    return pieces_.empty();
}

int PWLFunction::PieceCount() const
{
    return pieces_.size();
}

const vector<LinearFunction>& PWLFunction::Pieces() const
{
    return pieces_;
}

const LinearFunction& PWLFunction::Piece(int i) const
{
    return pieces_[i];
}

const LinearFunction& PWLFunction::operator[](int i) const
{
    return pieces_[i];
}

const LinearFunction& PWLFunction::FirstPiece() const
{
    return pieces_.front();
}

const LinearFunction& PWLFunction::LastPiece() const
{
    return pieces_.back();
}

int PWLFunction::PieceIncluding(double x) const
{
    // if x is outside the Domain(), throw exception.
    if (epsilon_bigger(domain_.left, x) || epsilon_smaller(domain_.right, x))
    {
        fail("PWLFunction::Value(" + STR(x) +") failed, because domain is " + STR(Domain()));
        return -1;
    }
    
    // Look for a piece that include x in their domain.
    for (int i = pieces_.size()-1; i >= 0; --i)
        if (pieces_[i].domain.Includes(x))
            return i;
    
    // The function is not continuous and x is not in the domain of any piece.
    fail("PWLFunction::Value(" + STR(x) +") failed, because x is not inside the domain of its pieces.");
    return -1;
}

Interval PWLFunction::Domain() const
{
    return domain_;
}

Interval PWLFunction::Image() const
{
    return image_;
}

double PWLFunction::Value(double x) const
{
    // if x is outside the Domain(), throw exception.
    if (epsilon_bigger(domain_.left, x) || epsilon_smaller(domain_.right, x))
    {
        fail("PWLFunction::Value(" + STR(x) +") failed, because domain is " + STR(Domain()));
        return -1;
    }

    // Attained-value evaluation (M5.9, design memo 13.1): at a jump abscissa the
    // value is the jump's ATTAINED endpoint, stored in the vertical's intercept.
    // Checker-loaded forward functions are left-continuous (attained = incoming,
    // so this matches the checker exactly); reflected functions (flip_time) are
    // right-continuous with attained = outgoing, which a fixed left-continuous
    // scan would get wrong. Scan front-to-back: a vertical whose abscissa is x
    // wins; otherwise the first piece containing x (for continuous functions all
    // candidates agree modulo the pre-existing slope*x+intercept ulp).
    {
        const LinearFunction* first = nullptr;
        for (int i = 0; i < (int) pieces_.size(); ++i)
        {
            const LinearFunction& p = pieces_[i];
            if (epsilon_bigger(p.domain.left, x)) break;
            if (!p.domain.Includes(x)) continue;
            if (p.is_vertical()) return p.intercept; // attained value at the jump
            // Near a narrow segment the tolerance can cover the entire
            // segment. Prefer actual containment over extrapolating its
            // neighbour, or extrapolating the narrow segment itself.
            if (!first || (x > first->domain.right && p.domain.left <= x && x <= p.domain.right
                    && (first->domain.IsPoint() || p.domain.IsPoint())))
                first = &p;
        }
        if (first) return first->Value(x);
    }

    // The function is not continuous and x is not in the domain of any piece.
    fail("PWLFunction::Value(" + STR(x) +") failed, because x is not inside the domain of its pieces.");
    return -1;
}

double PWLFunction::operator()(double x) const
{
    return Value(x);
}

bool PWLFunction::TryValue(double x, double* value) const
{
    if (epsilon_bigger(domain_.left, x) || epsilon_smaller(domain_.right, x)) return false;
    const LinearFunction* first = nullptr;
    for (int i = 0; i < (int) pieces_.size(); ++i)
    {
        const LinearFunction& p = pieces_[i];
        if (epsilon_bigger(p.domain.left, x)) break;
        if (!p.domain.Includes(x)) continue;
        if (p.is_vertical()) { *value = p.intercept; return true; }
        if (!first) first = &p;
    }
    if (!first) return false;
    *value = first->Value(x);
    return true;
}

double PWLFunction::PreValue(double y) const
{
    if (epsilon_bigger(image_.left, y) || epsilon_smaller(image_.right, y))
    {
        fail("PWLFunction::PreValue(" + STR(y) +") failed, because image is " + STR(Image()));
        return -1;
    }
    
    // Look for a piece that include x in their domain.
    for (int i = (int)pieces_.size()-1; i >= 0; --i)
        if (pieces_[i].image.Includes(y))
            return pieces_[i].PreValue(y);
    
    // The function is not continuous and x is not in the domain of any piece.
    fail("PWLFunction::PreValue(" + STR(y) +") failed, because y is not inside the domain of its pieces.");
    return -1;
}

double PWLFunction::MinValueAt(double x) const
{
    double best = INFTY;
    for (int i = 0; i < (int) pieces_.size(); ++i)
    {
        const LinearFunction& p = pieces_[i];
        if (epsilon_bigger(p.domain.left, x)) break;
        if (!p.domain.Includes(x)) continue;
        double v;
        if (p.is_choice_vertical()) v = min(p.image);
        else if (p.is_vertical()) v = p.intercept; // jump: attained only
        else v = p.Value(x);
        best = std::min(best, v);
    }
    if (best == INFTY)
        fail("PWLFunction::MinValueAt(" + STR(x) + ") failed, no piece covers x.");
    return best;
}

PWLFunction PWLFunction::Compose(const PWLFunction& g) const
{
    PWLFunction fog; // fog is the composition of this function (f) and g, i.e. fog(x) == f(g(x)).
    
    auto& f = *this;
    int i = 0;
    for (int j = 0; j < g.PieceCount(); ++j)
    {
        // Put i inside bounds.
        i = max(0, min(f.PieceCount()-1, i));

        // M5.9 (design memo 13.2): verticals in g dispatch on their kind.
        if (g[j].is_vertical())
        {
            double x0 = g[j].domain.left;
            if (g[j].is_choice_vertical())
            {
                // CHOICE vertical (inverse of a plateau): every y in the span is
                // genuinely attainable (a real departure choice), so SWEEP f over
                // the span at x0 — this prices the waiting/departure choice. The
                // swept pieces are themselves choice verticals of fog.
                double lo = g[j].image.left, hi = g[j].image.right;
                while (i > 0 && epsilon_bigger_equal(max(dom(f[i-1])), lo)) --i;
                while (i < f.PieceCount() && epsilon_smaller(max(dom(f[i])), lo)) ++i;
                for (; i < f.PieceCount() && dom(f[i]).Intersects(Interval(lo, hi)); ++i)
                {
                    Interval inter = dom(f[i]).Intersection(Interval(lo, hi));
                    LinearFunction v(Point2D(x0, f[i](inter.left)), Point2D(x0, f[i](inter.right)));
                    fog.AddPiece(v.is_vertical() ? v.as_choice_vertical() : v);
                }
                continue;
            }
            // JUMP vertical (12.3): pointwise semantics; the interior of the
            // span is unattained and DISCARDED (sweeping it would add
            // unattainable values to the image, corrupting minima and bounds).
            // The span is clamped into dom(f): emitting nothing while any part
            // is covered would punch a hole in dom(fog) at x0.
            double y_att = g[j].intercept;
            double y_other = (y_att == g[j].image.left) ? g[j].image.right : g[j].image.left;
            double flo = f.Domain().left, fhi = f.Domain().right;
            // (1.8.0) Clamping is only meaningful when the span meets dom(f).
            // A jump that lies entirely outside it has no image under f: the
            // clamp used to emit a point at an end of dom(f) there, which made
            // fog defined at abscissae where it is not (a route evaluated as
            // feasible, and shorter, at a departure it cannot use).
            if (epsilon_bigger(std::min(y_att, y_other), fhi) || epsilon_smaller(std::max(y_att, y_other), flo)) continue;
            double y1 = min(fhi, max(flo, y_att));
            double y2 = min(fhi, max(flo, y_other));
            // Hole-tolerant (M5.9): f may carry interior domain holes
            // (post-domination durations); an endpoint landing in a hole
            // contributes nothing at x0 rather than failing.
            double v1, v2;
            bool h1 = f.TryValue(y1, &v1), h2 = f.TryValue(y2, &v2);
            if (h1 && h2)
                fog.AddPiece(LinearFunction(Point2D(x0, v1), Point2D(x0, v2)));
            else if (h1)
                fog.AddPiece(LinearFunction(Point2D(x0, v1), Point2D(x0, v1)));
            else if (h2)
                fog.AddPiece(LinearFunction(Point2D(x0, v2), Point2D(x0, v2)));
            continue;
        }

        // If g[j] is constant, image is a single y = min(img(g[j])) = max(img(g[j])).
        if (epsilon_equal(g[j].slope, 0.0))
        {
            double y = min(img(g[j]));

            // Find (unique) piece f[i] with img(g[j]) \subseteq dom(f[i]) if exists.
            while (i < f.PieceCount()-1 && epsilon_smaller(max(dom(f[i])), y)) ++i;
            while (i > 0 && epsilon_bigger(min(dom(f[i])), y)) --i;

            // M13.0: if a VERTICAL of f sits exactly at y, the first covering
            // piece (the one ENDING at y) carries a one-sided limit, not the
            // pointwise value: a jump attains only its intercept (13.1) and a
            // choice vertical is set-valued with min semantics (21/n). Scan
            // every piece at y and prefer the vertical's contribution. Only
            // verticals divert from the legacy first-piece evaluation, so
            // jump-free functions keep bit-identical arithmetic.
            bool vertical_at_y = false;
            double y_val = 0.0;
            for (int k = max(0, i); k < f.PieceCount() && epsilon_smaller_equal(min(dom(f[k])), y); ++k)
            {
                if (!f[k].is_vertical() || !dom(f[k]).Includes(y)) continue;
                double v = f[k].is_choice_vertical() ? min(f[k].image) : f[k].intercept;
                if (!vertical_at_y || v < y_val) y_val = v;
                vertical_at_y = true;
            }
            if (vertical_at_y)
                fog.AddPiece(LinearFunction({min(dom(g[j])), y_val}, {max(dom(g[j])), y_val}));
            // If found f[i] such that dom(f[i]) \cap img(g[j]) \neq \emptyset, add the piece to fog.
            else if (i >= 0 && i < f.PieceCount() && dom(f[i]).Includes(y))
                fog.AddPiece(LinearFunction({min(dom(g[j])), f[i](y)}, {max(dom(g[j])), f[i](y)}));
        }
        // If g[j] is increasing.
        else if (epsilon_bigger(g[j].slope, 0.0))
        {
            // Find first piece f[i] such that max(dom(f[i])) >= min(img(g[j])).
            while (i > 0 && epsilon_bigger_equal(max(dom(f[i-1])), min(img(g[j])))) --i;
            while (i < f.PieceCount() && epsilon_smaller(max(dom(f[i])), min(img(g[j])))) ++i;
            
            // For each piece f[i] such that dom(f[i]) \cap img(g[j]) \neq \emptyset
            for (; i < f.PieceCount() && dom(f[i]).Intersects(img(g[j])); ++i)
            {
                // M5.9 (13.2) / M13.0: a vertical of f at y0 = g(x0), reached by
                // a strictly increasing g, becomes the SAME vertical of fog at
                // x0: span and kind preserved, attained/representative endpoint
                // first so the intercept carries over. The generic path would
                // collapse it to a point at one value; for a CHOICE vertical
                // that loses the span minimum, and downstream MinValueAt and
                // candidate-side domination then over-estimate the label's
                // duration and price columns out (the M13.0 incompleteness
                // class; the pre-M13.0 code preserved only JUMP verticals).
                // M13.3: extending the rule to CHOICE verticals is exact-path
                // arithmetic. On jump-free instances it departs from the audited
                // v1.0.0 collapse and over-certifies, so it is gated.
                if (f[i].is_jump_vertical() || (step_exact_arithmetic() && f[i].is_vertical()))
                {
                    double y0 = f[i].domain.left;
                    if (img(g[j]).Includes(y0))
                    {
                        double x0 = g[j].PreValue(y0);
                        double v_att = f[i].intercept;
                        double v_other = (v_att == f[i].image.left) ? f[i].image.right : f[i].image.left;
                        LinearFunction v(Point2D(x0, v_att), Point2D(x0, v_other));
                        if (f[i].is_choice_vertical() && v.is_vertical()) v = v.as_choice_vertical();
                        fog.AddPiece(v);
                    }
                    continue;
                }
                // Find intersection.
                Interval inter = dom(f[i]).Intersection(img(g[j]));
                double left = g[j].PreValue(inter.left), right = g[j].PreValue(inter.right);
                fog.AddPiece(LinearFunction({left, f[i](inter.left)}, {right, f[i](inter.right)}));
            }
        }
        // If g[j] is decreasing.
        else if (epsilon_smaller(g[j].slope, 0.0))
        {
            // Find last piece f[i] such that min(dom(f[i])) <= max(img(g[j])).
            while (i < f.PieceCount()-1 && epsilon_smaller_equal(min(dom(f[i+1])), max(img(g[j])))) ++i;
            while (i > 0 && epsilon_bigger(min(dom(f[i])), max(img(g[j])))) --i;
            
            // For each piece f[i] such that dom(f[i]) \cap img(g[j]) \neq \emptyset
            for (; i >= 0 && i < f.PieceCount() && dom(f[i]).Intersects(img(g[j])); --i)
            {
                // Find intersection.
                Interval inter = dom(f[i]).Intersection(img(g[j]));
                double left = g[j].PreValue(inter.right), right = g[j].PreValue(inter.left);
                fog.AddPiece(LinearFunction({left, f[i](inter.right)}, {right, f[i](inter.left)}));
            }
        }
    }
    return fog;
}

PWLFunction PWLFunction::Inverse() const
{
    if (Empty()) return PWLFunction();

    // Faithful breakpoint list (xs, ys). A vertical piece (a value jump) is
    // read from its IMAGE endpoints — Value returns only the left-continuous
    // (lower) value, but image = [lo, hi] retains the jump. A non-first piece's
    // left endpoint coincides with the previous piece's right endpoint, so we
    // append only right endpoints.
    std::vector<double> xs, ys;
    xs.reserve(pieces_.size() + 1);
    ys.reserve(pieces_.size() + 1);
    for (const LinearFunction& p : pieces_)
    {
        double xl = p.domain.left, xr = p.domain.right, yl, yr;
        if (p.is_vertical()) { yl = p.image.left; yr = p.image.right; }
        else { yl = p.slope * xl + p.intercept; yr = p.slope * xr + p.intercept; }
        if (xs.empty()) { xs.push_back(xl); ys.push_back(yl); }
        else if (xl == xs.back() && yl != ys.back())
        {
            // (1.8.0) Bare value jump: this piece starts, at the abscissa where
            // the previous one ends, at a different value, and no vertical
            // piece sits in between. The comment above does not hold then, and
            // appending the right endpoint only would join (x, y_before) to the
            // right end of this piece by a chord over its whole width, i.e. an
            // inverse that is too large on the image of the piece.
            // On a jump-free solve nothing changes: the input has no declared
            // step, a gap between consecutive pieces is a residue of the
            // construction of the function. Keep the historical rule here.
            const double gap = yl - ys.back();
            if (step_exact_arithmetic())
            {
                // Step-carrying solve: an upward bare jump denotes the same
                // function as a JUMP vertical (left-continuous, lower value
                // attained), so its upper endpoint is kept and the inverse gets
                // the plateau. A downward one is not a non-decreasing function.
                if (epsilon_bigger(gap, 0.0)) { xs.push_back(xl); ys.push_back(yl); }
                else if (epsilon_smaller(gap, 0.0))
                    throw BareJumpError("PWLFunction::Inverse: downward value jump", xl, ys.back(), yl);
            }
        }
        else if (step_exact_arithmetic() && xl > xs.back())
            throw BareJumpError("PWLFunction::Inverse: domain gap", xl, ys.back(), yl);
        xs.push_back(xr); ys.push_back(yr);
    }

    // The inverse of a NON-DECREASING PWL is the exact coordinate swap
    // (xs <-> ys): both vectors are non-decreasing, a value jump (duplicate x)
    // becomes a plateau (duplicate y) and vice versa, with no numerical error.
    // This is the operation the 1e-3 bridging existed to avoid; arrival /
    // departure functions (the only callers) are non-decreasing. For a
    // non-monotone function we fall back to goc's max{x : f(x)=y} behavior.
    bool non_decreasing = true;
    for (size_t i = 1; i < ys.size(); ++i)
        if (epsilon_smaller(ys[i], ys[i - 1])) { non_decreasing = false; break; }

    if (!non_decreasing)
    {
        // (1.8.0) On a step-carrying solve the callers only invert arrival
        // functions, which are non-decreasing. The fallback below is not exact
        // on value jumps, so a decreasing function is refused there.
        if (step_exact_arithmetic())
        {
            size_t k = 1;
            while (k < ys.size() && !epsilon_smaller(ys[k], ys[k - 1])) ++k;
            throw BareJumpError("PWLFunction::Inverse: function is not non-decreasing", xs[k], ys[k - 1], ys[k]);
        }
        PWLFunction g;
        for (auto& p: Pieces()) g = Max(g, PWLFunction({p.Inverse()}));
        return g;
    }

    PWLFunction inv;
    for (size_t i = 0; i + 1 < ys.size(); ++i)
    {
        // M5.9 (13.2): a plateau of f (duplicate y over distinct x) inverts into
        // a CHOICE vertical: every x in [xs[i], xs[i+1]] genuinely attains ys[i],
        // so the inverse is set-valued there. Its representative (intercept,
        // listed first) is the LATEST x: goc's historical max{x : f(x) = y}
        // inverse semantics, the duration-optimal departure for dep = arr^-1.
        // At the current call sites every plateau-to-vertical inversion is a
        // choice (arr is never rebuilt by re-inverting dep, so jump-origin
        // plateaus in dep are never re-inverted here).
        if (ys[i] == ys[i + 1] && xs[i] != xs[i + 1])
            inv.AddPiece(LinearFunction(Point2D(ys[i], xs[i + 1]),
                                        Point2D(ys[i], xs[i])).as_choice_vertical());
        else
            inv.AddPiece(LinearFunction(Point2D(ys[i], xs[i]), Point2D(ys[i + 1], xs[i + 1])));
    }
    return inv;
}

namespace
{
// The endpoint values of a piece for exact graph transforms (M5.9). For a
// vertical: (attained, other) per the 13.1 convention (attained == intercept).
// For an ordinary piece: the sweep endpoint values.
inline std::pair<double, double> piece_values(const LinearFunction& p)
{
    if (p.is_vertical())
    {
        double attained = p.intercept;
        double other = (attained == p.image.left) ? p.image.right : p.image.left;
        return {attained, other};
    }
    return {p.slope * p.domain.left + p.intercept, p.slope * p.domain.right + p.intercept};
}
} // namespace

PWLFunction PWLFunction::FlipTime(double t_max) const
{
    // g(x) = f(t_max - x): traverse pieces back-to-front, each abscissa moves by
    // ONE IEEE subtraction (platform-stable, no epsilon logic). A vertical keeps
    // its attained endpoint first (13.1), so g's pointwise value at the reflected
    // jump abscissa equals f's at the original one.
    PWLFunction g;
    for (int i = (int) pieces_.size() - 1; i >= 0; --i)
    {
        const LinearFunction& p = pieces_[i];
        auto [v1, v2] = piece_values(p);
        if (p.is_vertical())
        {
            LinearFunction v({t_max - p.domain.left, v1}, {t_max - p.domain.left, v2});
            g.AddPiece(p.is_choice_vertical() ? v.as_choice_vertical() : v);
        }
        else
            g.AddPiece(LinearFunction({t_max - p.domain.right, v2}, {t_max - p.domain.left, v1}));
    }
    return g;
}

PWLFunction PWLFunction::FlipValue(double t_max) const
{
    // h(x) = t_max - f(x): values move by one IEEE subtraction each; attained
    // endpoints stay attained (13.1).
    PWLFunction h;
    for (const LinearFunction& p : pieces_)
    {
        auto [v1, v2] = piece_values(p);
        if (p.is_vertical())
        {
            LinearFunction v({p.domain.left, t_max - v1}, {p.domain.left, t_max - v2});
            h.AddPiece(p.is_choice_vertical() ? v.as_choice_vertical() : v);
        }
        else
            h.AddPiece(LinearFunction({p.domain.left, t_max - v1}, {p.domain.right, t_max - v2}));
    }
    return h;
}

PWLFunction PWLFunction::RestrictDomain(const Interval& domain) const
{
    PWLFunction f;
    for (auto& p: Pieces())
    {
        if (!domain.Intersects(p.domain)) continue;
        f.AddPiece(p.RestrictDomain(domain));
    }
    return f;
}

PWLFunction PWLFunction::RestrictImage(const Interval& image) const
{
    PWLFunction f;
    for (auto& p: Pieces())
    {
        if (!image.Intersects(p.image)) continue;
        f.AddPiece(p.RestrictImage(image));
    }
    return f;
}

bool PWLFunction::check_invariant() const
{
    if (pieces_.empty()) return domain_ == Interval(INFTY, -INFTY) && image_ == Interval(INFTY, -INFTY);
    
    // Check that the domain is the union of the pieces domains.
    Interval domain = pieces_.front().domain;
    for (auto& p: pieces_) domain = domain.Union(p.domain);
    if (domain != domain_) return false;
    
    // Check that the image is the union of the pieces images.
    Interval image = pieces_.front().image;
    for (auto& p: pieces_) image = image.Union(p.image);
    if (image != image_) return false;
    
    return true;
}

bool PWLFunction::check_normalization() const {
    if (pieces_.empty()) return domain_ == Interval(INFTY, -INFTY) && image_ == Interval(INFTY, -INFTY);
    
    
    for (size_t i = 1; i < pieces_.size(); ++i)
    {
        // Check that the adjacent pieces have adjacent domains.
        if (epsilon_different(pieces_[i].domain.left, pieces_[i-1].domain.right) ||
            epsilon_different(pieces_[i].Value(pieces_[i].domain.left), pieces_[i-1].Value(pieces_[i-1].domain.right)))
        {
            std::cerr << "PWLFunction::check_normalization: pieces have non-adjacent domains "
                        << pieces_[i-1].domain << " and " << pieces_[i].domain 
                        << " at indices " << i-1 << " and " << i
                        << ". Values are " << pieces_[i-1].Value(pieces_[i-1].domain.right)
                        << " and " << pieces_[i].Value(pieces_[i].domain.left)
                        << std::endl;
            return false;
        }
        // Check that adjascent domains are of increasing values
        if (pieces_[i].domain.right <= pieces_[i-1].domain.left)
        {
            std::cerr << "PWLFunction::check_normalization: pieces have non-increasing domains "
                        << pieces_[i-1].domain << " and " << pieces_[i].domain 
                        << " at indices " << i-1 << " and " << i
                        << std::endl;
            return false;
        }
    }

    // Check that no piece is the continuation of the previous piece.
    for (size_t i = 1; i < pieces_.size(); ++i)
    {
        if (pieces_[i-1].domain.right == pieces_[i].domain.left &&
            epsilon_equal(pieces_[i-1].Value(pieces_[i-1].domain.right), pieces_[i].Value(pieces_[i].domain.left)) &&
            epsilon_equal(pieces_[i-1].slope, pieces_[i].slope))
        {   
            std::cerr << "PWLFunction::check_normalization: pieces are continuations of each other "
                        << pieces_[i-1].domain << " and " << pieces_[i].domain 
                        << " at indices " << i-1 << " and " << i
                        << ". Slopes are " << pieces_[i-1].slope << " and " << pieces_[i].slope
                        << std::endl;
            return false;
        }
    }
    
    return true;
}

bool PWLFunction::check_continuity() const 
{
	if (pieces_.empty()) return domain_ == Interval(INFTY, -INFTY) && image_ == Interval(INFTY, -INFTY);

	// Check that the pieces are continuous.
	for (size_t i = 1; i < pieces_.size(); ++i)
	{
		if (!epsilon_equal(pieces_[i-1].domain.right, pieces_[i].domain.left) ||
			!epsilon_equal(pieces_[i-1].Value(pieces_[i-1].domain.right), pieces_[i].Value(pieces_[i].domain.left)))
		{
			std::cerr << "PWLFunction::check_continuity: discontinuity found between pieces "
				<< " at indices " << i-1 << " and " << i
				<< "piece n°" << i - 1 << " right endpoint: (" << pieces_[i-1].domain.right << ", "
				<< pieces_[i-1].Value(pieces_[i-1].domain.right) << ") and "
				<< "piece n°" << i << " left endpoint: (" << pieces_[i].domain.left << ", "
				<< pieces_[i].Value(pieces_[i].domain.left) << ")"
				<< std::endl;
			return false;
		}
	}

	return true;
}

const std::pair<std::vector<double>, std::vector<double>> PWLFunction::copy_breakpoints_and_values() const
{
    std::vector<double> breakpoints;
    std::vector<double> values;

    // If there are no pieces, return empty vectors.
    if (pieces_.empty())
    {
        return {breakpoints, values}; // return empty vectors
    }

	#ifndef NDEBUG
	// Ensure continuity of the pieces.
	if (!check_continuity()) {
		Print(std::cerr);
		throw std::runtime_error("PWLFunction::copy_breakpoints_and_values: discontinuity found in the pieces.");
	}
	#endif

    for (auto& p: pieces_)
    {
        // Note that we expect the pieces to be over a continuous domain
        // so adjascent pieces share breakpoints.
        if (breakpoints.empty())
        {
            breakpoints.push_back(p.domain.left);
            breakpoints.push_back(p.domain.right);
            values.push_back(p.Value(p.domain.left));
            values.push_back(p.Value(p.domain.right));
        }
        else
        {
            // check that the last breakpoint matches the first of the current piece
            // else throw an error.
			// #ifndef NDEBUG
            // if (!epsilon_equal(breakpoints.back(), p.domain.left) ||
            //     !epsilon_equal(values.back(), p.Value(p.domain.left)))
            // {
            //     std::cerr << "PWLFunction::get_breakpoints_and_values: discontinuity found between pieces. "
            //                 << "Last point: (" << breakpoints.back() << ", "
            //                 << values.back() << ") and "
            //                 << "first point of current piece: (" << p.domain.left << ", "
            //                 << p.Value(p.domain.left) << ")" << std::endl;
            //     Print(std::cerr);
            //     throw std::runtime_error("PWLFunction::get_breakpoints_and_values: discontinuity found between pieces.");
            // }
			// #endif
            // add the right endpoint of the current piece
            breakpoints.push_back(p.domain.right);
            values.push_back(p.Value(p.domain.right));
        }
    }
    return {breakpoints, values};
}

void PWLFunction::Print(std::ostream& os) const
{
    os << "[";
    for (int i = 0; i < PieceCount(); ++i)
    {
        if (i > 0) os << ", ";
        os << Piece(i);
    }
    os << "]";
}

bool PWLFunction::operator==(const PWLFunction& f) const
{
    if (PieceCount() != f.PieceCount()) return false;
    for (int i = 0; i < PieceCount(); ++i) if (Piece(i) != f.Piece(i)) return false;
    return true;
}

bool PWLFunction::operator!=(const PWLFunction& f) const
{
    return !(*this == f);
}

void PWLFunction::UpdateImage()
{
    image_ = {INFTY, -INFTY};
    for (auto& p: pieces_)
    {
        image_.left = min(image_.left, p.image.left);
        image_.right = max(image_.right, p.image.right);
    }
}

void from_json(const json& j, PWLFunction& f)
{
    for (auto& p: j) f.AddPiece(p);
}

void to_json(json& j, const PWLFunction& f)
{
    j = vector<LinearFunction>();
    for (auto& p: f.Pieces()) j.push_back(p);
}

string to_string(const PWLFunction& f)
{
    ostringstream msg;
    msg << "PWLFunction" << endl;

    // print domain and image intervals
    msg << setw(14) << f.Domain() << setw(14) << f.Image() << endl;
    
    vector<double> xs;
    vector<double> ys;
    for (size_t i = 0; i < f.Pieces().size(); ++i)
    {
        auto&p = f.Pieces()[i];
        xs.push_back(p.domain.left);
        xs.push_back(p.domain.right);
        ys.push_back(p.image.left);
        ys.push_back(p.image.right);
        
        if (i >= f.Pieces().size() - 1) // if last piece
        {
            msg << setw(26) << setprecision(6) << fixed << p.domain.left << setw(26) << setprecision(6) << fixed << p.image.left << endl;
            msg << setw(26) << setprecision(6) << fixed << p.domain.right << setw(26) << setprecision(6) << fixed << p.image.right << endl; 
        }
        else
        {
            msg << setw(26) << setprecision(6) << fixed << p.domain.left << setw(26) << setprecision(6) << fixed << p.image.left << endl;
        }
    }
    // print vectors, using goc/print/print_utils.h '<<'
    print_padded_vectors(msg, xs, ys);
    // msg << f.DomainBreakpoints();
    // msg << f.ImageBreakpoints();
    return msg.str();
}

namespace
{
// M5.9/M13.0/M13.3: when both operands of a piecewise sweep end at the same
// abscissa but one of them still has a piece STACKED there, advancing both
// would drop that piece; hold the other operand so it still meets it.
//
//   step-exact (M13.0): hold for any stacked piece, i.e. a vertical OR a
//     zero-width point starting exactly at the boundary. The pre-M13.0 rule
//     held only when the CURRENT piece was non-vertical, so a stack of
//     verticals lost its tail at operand exhaustion (the Rifki-17 witness
//     label kept one of eight swept departure choices and over-estimated its
//     duration).
//   legacy (v1.0.0, in force on jump-free solves): hold only for a boundary
//     VERTICAL following a non-vertical current piece.
bool hold_back_for_stacked_piece(const PWLFunction& f, int i, const LinearFunction& current)
{
    if (i + 1 >= f.PieceCount()) return false;
    const LinearFunction& next = f.Piece(i + 1);
    if (!epsilon_equal(next.domain.left, current.domain.right)) return false;
    if (step_exact_arithmetic()) return next.is_vertical() || next.domain.IsPoint();
    return next.is_vertical() && !current.is_vertical();
}
}  // namespace

PWLFunction operator+(const PWLFunction& f, const PWLFunction& g)
{
    PWLFunction h;
    // Label durations can contain stacked departure choices on jump-free
    // inputs. At a scalar point operand, advancing after the first choice
    // discards attainable lower durations. Keep this repair confined to legacy
    // CHOICE-to-CHOICE tails, leaving JUMP attainment and step-mode rules intact.
    const bool legacy = !step_exact_arithmetic();
    const bool f_scalar_point = legacy && f.PieceCount() == 1 && !f.Piece(0).is_vertical()
        && f.Piece(0).domain.left == f.Piece(0).domain.right;
    const bool g_scalar_point = legacy && g.PieceCount() == 1 && !g.Piece(0).is_vertical()
        && g.Piece(0).domain.left == g.Piece(0).domain.right;
    int i = 0, j = 0;
    while (i < f.PieceCount() && j < g.PieceCount())
    {
        auto& pf = f.Piece(i), &pg = g.Piece(j);
        if (pf.domain.Intersects(pg.domain))
        {
            double left = max(pf.domain.left, pg.domain.left), right = min(pf.domain.right, pg.domain.right);
            if (pf.is_vertical() || pg.is_vertical())
            {
                // M5.9: a value jump in either operand -> a value jump in the sum
                // at the same abscissa x0 (== left == right). The sum's image is
                // the jump's image shifted by the other (continuous) function's
                // value there; if both jump, the two images add. M13.0: pair
                // attained-with-attained and limit-with-limit via sweep_endpoints
                // (13.1), exactly as operator* does — the previous image-sorted
                // lo/hi pairing mistagged the sum's attained value on verticals
                // whose attained endpoint is the high one (down-jumps, flip
                // products), corrupting Value/MinValueAt/domination downstream.
                // M13.3: gated. The image-sorted pairing is the audited v1.0.0
                // arithmetic and stays in force on jump-free solves.
                double f_in, f_out, g_in, g_out;
                if (step_exact_arithmetic())
                {
                    std::tie(f_in, f_out) = pf.is_vertical() ? pf.sweep_endpoints()
                                                             : std::make_pair(pf.Value(left), pf.Value(left));
                    std::tie(g_in, g_out) = pg.is_vertical() ? pg.sweep_endpoints()
                                                             : std::make_pair(pg.Value(left), pg.Value(left));
                }
                else
                {
                    f_in  = pf.is_vertical() ? pf.image.left  : pf.Value(left);
                    f_out = pf.is_vertical() ? pf.image.right : pf.Value(left);
                    g_in  = pg.is_vertical() ? pg.image.left  : pg.Value(left);
                    g_out = pg.is_vertical() ? pg.image.right : pg.Value(left);
                }
                LinearFunction v({left, f_in + g_in}, {left, f_out + g_out});
                bool jump = pf.is_jump_vertical() || pg.is_jump_vertical();
                if (v.is_vertical() && !jump) v = v.as_choice_vertical();
                h.AddPiece(v);
            }
            else
                h.AddPiece(LinearFunction({left, pf.Value(left)+pg.Value(left)}, {right, pf.Value(right)+pg.Value(right)}));
        }
        // Stacked-boundary hold-back (see hold_back_for_stacked_piece above).
        bool f_stack_next = hold_back_for_stacked_piece(f, i, pf);
        bool g_stack_next = hold_back_for_stacked_piece(g, j, pg);
        if (g_scalar_point && pf.is_choice_vertical() && i + 1 < f.PieceCount()
            && f.Piece(i + 1).is_choice_vertical()
            && f.Piece(i + 1).domain.left == pg.domain.left) f_stack_next = true;
        if (f_scalar_point && pg.is_choice_vertical() && j + 1 < g.PieceCount()
            && g.Piece(j + 1).is_choice_vertical()
            && g.Piece(j + 1).domain.left == pf.domain.left) g_stack_next = true;
        if (epsilon_equal(pf.domain.right, pg.domain.right))
        {
            if (f_stack_next) { ++i; }
            else if (g_stack_next) { ++j; }
            else { ++i; ++j; }
        }
        else if (epsilon_smaller(pf.domain.right, pg.domain.right)) { ++i; }
        else { ++j; }
    }
    return h;
}

PWLFunction operator-(const PWLFunction& f, const PWLFunction& g)
{
    return f + g * -1.0;
}

PWLFunction operator*(const PWLFunction& f, const PWLFunction& g)
{
    PWLFunction h;
    int i = 0, j = 0;
    while (i < f.PieceCount() && j < g.PieceCount())
    {
        auto& pf = f.Piece(i), &pg = g.Piece(j);
        if (pf.domain.Intersects(pg.domain))
        {
            double left = max(pf.domain.left, pg.domain.left), right = min(pf.domain.right, pg.domain.right);
            if (pf.is_vertical() || pg.is_vertical())
            {
                // M5.9: a value jump in either operand -> a value jump in the
                // product at the same abscissa x0 (== left == right, since a
                // zero-width operand pins the overlap to a point). Pair incoming
                // with incoming and outgoing with outgoing; a vertical contributes
                // its two image endpoints (Value() returns only the incoming one,
                // which would collapse the jump), a continuous operand its value
                // at x0 for both.
                auto [f_in, f_out] = pf.is_vertical() ? pf.sweep_endpoints()
                                                      : std::make_pair(pf.Value(left), pf.Value(left));
                auto [g_in, g_out] = pg.is_vertical() ? pg.sweep_endpoints()
                                                      : std::make_pair(pg.Value(left), pg.Value(left));
                LinearFunction v({left, f_in * g_in}, {left, f_out * g_out});
                bool jump = pf.is_jump_vertical() || pg.is_jump_vertical();
                if (v.is_vertical() && !jump) v = v.as_choice_vertical();
                h.AddPiece(v);
            }
            else
                h.AddPiece(LinearFunction({left, pf.Value(left)*pg.Value(left)}, {right, pf.Value(right)*pg.Value(right)}));
        }
        // Stacked-boundary hold-back (see hold_back_for_stacked_piece above).
        bool f_stack_next = hold_back_for_stacked_piece(f, i, pf);
        bool g_stack_next = hold_back_for_stacked_piece(g, j, pg);
        if (epsilon_equal(pf.domain.right, pg.domain.right))
        {
            if (f_stack_next) { ++i; }
            else if (g_stack_next) { ++j; }
            else { ++i; ++j; }
        }
        else if (epsilon_smaller(pf.domain.right, pg.domain.right)) { ++i; }
        else { ++j; }
    }
    return h;
}

PWLFunction operator+(const PWLFunction& f, double a)
{
    return f + PWLFunction::ConstantFunction(a, f.Domain());
}

PWLFunction operator+(double a, const PWLFunction& f)
{
    return f + a;
}

PWLFunction operator-(const PWLFunction& f, double a)
{
    return f + (-1 * a);
}

PWLFunction operator-(double a, const PWLFunction& f)
{
    return f * -1.0 + a;
}

PWLFunction operator*(const PWLFunction& f, double a)
{
    return f * PWLFunction::ConstantFunction(a, f.Domain());
}

PWLFunction operator*(double a, const PWLFunction& f)
{
    return f * a;
}

PWLFunction Max(const PWLFunction& f_orig, const PWLFunction& g_orig)
{
    PWLFunction f = f_orig, g = g_orig;
    PWLFunction h;
    int i = 0, j = 0;
    while (i < f.PieceCount() && j < g.PieceCount())
    {
        auto& pf = (LinearFunction&)f.Piece(i);
        auto& pg = (LinearFunction&)g.Piece(j);
        // If pf has a part before pg.
        if (epsilon_smaller(pf.domain.left, pg.domain.left))
        {
            // M5.9: a vertical with no counterpart passes through verbatim (the
            // two-point reconstruction below collapses it to its attained value
            // and, worse, the image.left mutation corrupts the span).
            if (pf.is_vertical()) { h.AddPiece(pf); ++i; continue; }
            double l = pf.domain.left, r = min(pf.domain.right, pg.domain.left);
            h.AddPiece(LinearFunction(Point2D(l, pf.Value(l)), Point2D(r, pf.Value(r))));
            pf.domain.left = r;
            pf.image.left = pf.Value(r);
            if (epsilon_equal(r, pf.domain.right)) ++i;
        }
        else if (epsilon_smaller(pg.domain.left, pf.domain.left))
        {
            if (pg.is_vertical()) { h.AddPiece(pg); ++j; continue; }
            double l = pg.domain.left, r = min(pg.domain.right, pf.domain.left);
            h.AddPiece(LinearFunction(Point2D(l, pg.Value(l)), Point2D(r, pg.Value(r))));
            pg.domain.left = r;
            pg.image.left = pg.Value(r);
            if (epsilon_equal(r, pg.domain.right)) ++j;
        }
        else if (epsilon_equal(pf.domain.left, pg.domain.left))
        {
            // M5.9 (13.2): verticals meeting the other function at their
            // abscissa. The pointwise max of a span [lo, hi] against a value v
            // is the span [max(lo, v), max(hi, v)] with the attained endpoint
            // mapped through; the kind survives (jump wins over choice when
            // both are vertical, per the conservative mixing rule).
            if (pf.is_vertical() || pg.is_vertical())
            {
                double x0 = pf.domain.left;
                const LinearFunction* verts[2] = {nullptr, nullptr};
                double other_val = 0.0;
                if (pf.is_vertical() && pg.is_vertical()) { verts[0] = &pf; verts[1] = &pg; }
                else if (pf.is_vertical()) { verts[0] = &pf; other_val = pg.Value(x0); }
                else { verts[0] = &pg; other_val = pf.Value(x0); }
                double att, other;
                bool jump;
                if (verts[1])
                {
                    auto [a1, b1] = verts[0]->sweep_endpoints();
                    auto [a2, b2] = verts[1]->sweep_endpoints();
                    att = max(a1, a2); other = max(b1, b2);
                    jump = verts[0]->is_jump_vertical() || verts[1]->is_jump_vertical();
                }
                else
                {
                    auto [a1, b1] = verts[0]->sweep_endpoints();
                    att = max(a1, other_val); other = max(b1, other_val);
                    jump = verts[0]->is_jump_vertical();
                }
                if (att != other)
                {
                    LinearFunction v(Point2D(x0, att), Point2D(x0, other));
                    h.AddPiece(jump ? v : v.as_choice_vertical());
                }
                if (pf.is_vertical()) ++i; else { pf.domain.left = x0; }
                if (pg.is_vertical()) ++j; else { pg.domain.left = x0; }
                continue;
            }
            double inter = pf.Intersection(pg);
            double l = pf.domain.left;
            double r = min(pf.domain.right, pg.domain.right);
            if (epsilon_bigger(inter, l) && epsilon_smaller(inter, r)) r = inter;
            h.AddPiece(LinearFunction(Point2D(l, max(pf.Value(l), pg.Value(l))), Point2D(r, max(pf.Value(r), pg.Value(r)))));
            pf.domain.left = r;
            pg.domain.left = r;
            if (epsilon_equal(r, pf.domain.right)) ++i;
            if (epsilon_equal(r, pg.domain.right)) ++j;
        }
    }
    for (; i < f.PieceCount(); ++i) h.AddPiece(f.Piece(i));
    for (; j < g.PieceCount(); ++j) h.AddPiece(g.Piece(j));
    return h;
}

PWLFunction Max(const PWLFunction& f, double a)
{
    return Max(f, PWLFunction::ConstantFunction(a, f.Domain()));
}

PWLFunction Max(double a, const PWLFunction& f)
{
    return Max(f, a);
}

PWLFunction Min(const PWLFunction& f, const PWLFunction& g)
{
    return Max(f*-1.0, g*-1.0)*-1.0;
}

PWLFunction Min(const PWLFunction& f, double a)
{
    return Min(f, PWLFunction::ConstantFunction(a, f.Domain()));
}

PWLFunction Min(double a, const PWLFunction& f)
{
    return Min(f, a);
}

std::size_t PWLFunction::memory_footprint_bytes() const {
    // sizeof(*this) covers pieces_ header, any other members
    return sizeof(*this)
         + pieces_.capacity() * sizeof(LinearFunction);
}

double PWLFunction::compute_area() const 
{
    double area = 0.0;
    for (const auto& piece : pieces_) {
        // Area under the piece is the trapezoidal area
        // - base1 is y1 (the y-value at the start of the segment)
        // - base2 is y2 (the y-value at the end of the segment)
        // - height is (x2 - x1) (the width of the segment along the x-axis)
        area += ((piece.Value(piece.domain.left) + piece.Value(piece.domain.right)) * (piece.domain.right - piece.domain.left)) / 2.0;
    }
    return area;
}


} // namespace goc
