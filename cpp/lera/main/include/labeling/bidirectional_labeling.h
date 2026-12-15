//
// Created by Gonzalo Lera Romero.
// Grupo de Optimizacion Combinatoria (GOC).
// Departamento de Computacion - Universidad de Buenos Aires.
//

#ifndef NETWORKS2019_BIDIRECTIONAL_LABELING_H
#define NETWORKS2019_BIDIRECTIONAL_LABELING_H

#include <map>
#include <vector>
#include <tuple>

#include <goc/goc.h>
#include <nyr/nyr.h>

#include "bcp/pricing_problem.h"
#include "label.h"
#include "lazy_label.h"
#include "monodirectional_labeling.h"
#include "labeling_level.h"

namespace solver
{

class BidirectionalLabeling
{
public:
	int solution_limit; // Maximum number of solutions to obtain.
	goc::Duration time_limit; // Maximum execution time.
	std::ostream* screen_output; // Output log to this stream (if nullptr, then no output is available).
	bool closing_state; // true if Closing state (last-edge merge), false if Opening state (iterative merge).
	int merge_start; // after <merge_start> forward labels have been processed, start iterative-merge.
	bool partial; // Indicates if partial domination should be used.
	bool limited_extension; // Indicates if limited extension should be applied.
	bool lazy_extension; // Indicates if lazy extension is used.
	bool unreachable_strengthened; // Indicates if the strengthened version of unreachable vertices is used.
	bool sort_by_cost; // Indicate if the last level sorting by cost strategy is used.
	bool correcting; // Indicates if the correcting step is executed.
	bool symmetric; // Indicates if symmetric bidirectional labeling should be applied (or asymmetric if false).
	
	// Resolution level-specific parameters.
	bool elementary_check_relaxation; // Indicates if dominance S(M) \subseteq S(L) should be ignored (heuristically).
	bool cost_check_relaxation; // Indicates if dominance c_M(t) <= c_L(t) should be ignored (heuristically).
	bool ng_routes_relaxation; // Indicates if NG-routes relaxation is be used.

	// Near-zero column collection. With near_threshold > 0, merges whose
	// labeling reduced cost lies in [0, near_threshold) are also kept, in the
	// same vertex-set-keyed pool, and returned AFTER the negative routes in R
	// (at most near_limit of them, lowest reduced cost first). The labeling
	// itself never prunes on reduced cost, so only the merge stage does extra
	// work. The solution limit and every status still count NEGATIVE routes
	// only. last_negative_count is the number of leading negative routes in
	// the R of the last Run. Inactive (bit-identical legacy behaviour) when
	// near_threshold <= 0 or on the path-keyed step pool.
	// Decremental state-space relaxation for the Exact level. When
	// theta_relaxation is set, both labelings enforce elementarity on theta
	// only. Negative routes that repeat a vertex are NOT returned: they are
	// counted (last_nonelementary_count) and the vertices repeated by the most
	// negative ones are reported in last_repeated, for the caller to grow
	// theta. The relaxed pass proves that no negative elementary route exists
	// only when it Finished with last_nonelementary_count == 0.
	int packed_filter; // See MonodirectionalLabeling::packed_filter.
	// Cut-blind dominance for the current Run. Honoured only on the
	// heuristic levels (cost or elementarity relaxation).
	bool heuristic_cut_blind;
	// Last-arc merge walks the leftover forward queue's storage instead
	// of popping it. The pops only served to empty a queue that dies right
	// after, at one heap sift per entry over tens of millions of entries. The
	// set of merges is the same. Their order differs, which can change which
	// routes fill a saturated pool and which path wins an exact duration tie.
	bool last_arc_merge_iterate;
	bool theta_relaxation;
	nyr::VertexSet theta;
	std::vector<nyr::VertexSet> theta_local; // per-vertex memories (dynamic ng variant) when non-empty.
	int last_nonelementary_count;
	// Whether the last Run explored its whole (relaxed) space: labeling and
	// merges finished without hitting the pool, time or memory limits.
	bool last_complete;
	// Deterministic work budget for one Run: when positive, the Run
	// stops once forward plus backward extended labels reach it, without the
	// last-arc merge. last_budget_exhausted tells the caller. A Run stopped
	// this way proves nothing. last_extended is the extended-label count of
	// the last Run, whatever its outcome.
	long long extended_budget;
	bool last_budget_exhausted;
	long long last_extended;
	// Reject a merge before building the merged duration function when
	// a lower bound of its reduced cost already fails the acceptance test.
	// The bound adds the cut penalties shared between the two labels, which
	// the sorted-scan break ignores. It only skips merges the full test would
	// reject, so the routes found are unchanged.
	bool merge_prefilter;
	long long merge_prefilter_hits;
	nyr::VertexSet last_repeated;
	std::vector<goc::GraphPath> last_nonelementary_paths; // the most negative non-elementary routes.
	int theta_growth_routes; // number of most negative non-elementary routes feeding last_repeated.

	double near_threshold;
	int near_limit;
	int near_pool_cap; // hard cap on kept near entries (memory guard).
	int last_negative_count;
	// (1.8.0) Merge-time (labeling) duration of each route of the R of the last
	// Run, in the same order. Read by the bridge integrity counters only.
	std::vector<double> last_pool_durations;
	// Total across all passes, including near-zero candidates.
	long long empty_route_reconstructions = 0;
	int last_near_count;

	BidirectionalLabeling(
		const nyr::VRPInstance& vrp,
		const std::optional<TDNGRoutesParams>& ng_routes_params
	);
	
	// Runs the bidirectional labeling algorithm and leaves the negative reduced cost routes on the parameter R.
	// Returns: the execution information log.
	goc::BLBExecutionLog Run(
		const PricingProblem& pricing_problem, 
		std::vector<goc::Route>* R, 
		LabelingLevel level
	);
	
private:
	friend struct CorrectionInvariantTest;
	void RefreshCorrectedMergeLabels(int direction);

	// Sets the labeling level flags based on the given level.
	void setup_labeling_level_flag(
		LabelingLevel level
	);

	// Attempts to merge label l against all the labels in the opposite direction dominance structure.
	// 	w: 	l will be merged with all labels m in L such that v(m) == v(l) and v(parent(m)) == w.
	// 		if w == -1, then the check v(parent(m)) == w is ignored.
	void IterativeMerge(Label* l, const MonodirectionalLabeling::DominanceStructure& L);
	
	void LastArcMerge(LBQueue& qf, const MonodirectionalLabeling::DominanceStructure& Lb);
	
	void Merge(Label* l, Label* m);

	// Adds a solution to the pool S if it is the best yet found with those visited vertices.
	void AddSolution(const goc::GraphPath& p, double min_duration, double reduced_cost);

	// (kayros M5.2) Deadline of the current Run(), derived from time_limit at
	// entry; consulted inside IterativeMerge/LastArcMerge so merge loops are
	// interruptible (they had no time checks and could overshoot unboundedly).
	goc::Deadline run_deadline_;

	nyr::VRPInstance vrp_;

	// NG-route stuff
	const std::optional<TDNGRoutesParams>& ng_params_; // Parameters for the NG-routes.

	PricingProblem pp_; // Pricing problem provided in the Run method to be used in the labeling algorithm.
	MonodirectionalLabeling lbl_[2]; // lbl_[0] = forward, lbl_[1] = backward.
	MonodirectionalLabeling::DominanceStructure M[2]; // Processed labels are stored in M[v][q] sorted by min_cost(l).
	
	// Pool of negative reduced cost solutions found (indexed by their visited vertices).
	// We only keep the best solution for each set of visited vertices.
	std::unordered_map<nyr::VertexSet, goc::Route> S;
	// M13.0: on step-carrying instances (any vertical in a forward tau, i.e.
	// the exact value-jump path) the pool is instead keyed by PATH. The
	// set-key kept one ordering per set ranked by the merge-time duration
	// BOUND, but exact-path bounds carry search dust, so a truly-cheaper
	// ordering could be shadowed by a bound-cheaper one forever (Rifki-17
	// n=50: witness ordering checker-duration 2957 shadowed by a 2975
	// ordering with a lower bound; the pool exit reprices only the stored
	// path and the master never saw the witness column: certified
	// 21331 > 21319). Path-keying lets every ordering reach the checker-exact
	// repricing; the bridge dedups by path fingerprint anyway. M13.3: the gate
	// is the SOLVE being step-carrying, not per-operand vertical detection.
	// Jump-free instances DO carry CHOICE verticals. Jump-free solves keep the
	// legacy pool (container, order and size semantics bit-identical).
	bool step_pool_;
	std::map<goc::GraphPath, goc::Route> S_paths;
	// Labeling reduced cost of each pool entry and count of negative
	// ones; maintained only while the near-zero collection is active.
	std::unordered_map<nyr::VertexSet, double> S_rc;
	size_t negative_count_ = 0;
	size_t near_count_ = 0;
	double near_eff_ = 0.0; // threshold in force for the current Run (0 = legacy).
	bool theta_eff_ = false; // relaxation in force for the current Run.
	size_t nonelementary_count_ = 0;
	std::vector<std::pair<double, goc::GraphPath>> nonelementary_best_; // (reduced cost, route), bounded.
	size_t pool_size() const
	{
		if (step_pool_) return S_paths.size();
		return (near_eff_ > 0.0 ? negative_count_ : S.size()) + (theta_eff_ ? nonelementary_count_ : 0);
	}
};
} // namespace

#endif //NETWORKS2019_BIDIRECTIONAL_LABELING_H
