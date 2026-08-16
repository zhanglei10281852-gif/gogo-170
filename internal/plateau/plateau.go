// Package plateau reads an argon step-heating experiment.
//
// A sample is heated in steps; each step releases some fraction of the 39Ar in
// it and gives an apparent age. A well behaved sample gives a run of adjacent
// steps that all agree within uncertainty and between them release most of the
// gas. That run is the plateau, and its weighted mean is the age of the sample.
// A sample with no plateau has been disturbed, and the honest answer is to say
// so rather than to average the whole run.
package plateau

import (
	"fmt"
	"strings"

	"isochron/internal/quant"
)

// MinSteps is how many adjacent steps a plateau must contain.
const MinSteps = 3

// MinFraction is how much of the released 39Ar a plateau must account for.
const MinFraction = 0.50

// Tolerance is how many combined sigmas a step may sit from the plateau mean and
// still belong to it.
const Tolerance = 2.0

// Step is one heating step.
type Step struct {
	// Label is the temperature or the step number as the run recorded it.
	Label string
	// Fraction is the share of the total 39Ar released in this step.
	Fraction float64
	// Age is the apparent age of this step in years, with its uncertainty.
	Age quant.Value
}

// Result is the plateau that was found, or the best account of why none was.
type Result struct {
	// First and Last are the step numbers the plateau spans, counting from one.
	First int
	Last  int
	// Steps are the steps in the plateau, in run order.
	Steps []Step
	// Fraction is the share of the 39Ar the plateau accounts for.
	Fraction float64
	// Age is the weighted mean age of the plateau.
	Age quant.Value
	// MSWD is the mean squared weighted deviation of the plateau steps.
	MSWD float64
	// Total is how many steps the run had.
	Total int
}

// Span is how many steps the plateau covers.
func (r Result) Span() int { return len(r.Steps) }

// String prints the plateau the way a summary line does.
func (r Result) String() string {
	return fmt.Sprintf("steps %d-%d of %d, %.1f%% of 39Ar, age %s Ma, mswd %.3g",
		r.First, r.Last, r.Total, 100*r.Fraction, r.Age.Scale(1e-6).String(), r.MSWD)
}

// Validate checks a run before it is read.
func Validate(steps []Step) error {
	if len(steps) == 0 {
		return fmt.Errorf("a step-heating run needs at least one step")
	}
	total := 0.0
	for i, s := range steps {
		if s.Fraction <= 0 {
			return fmt.Errorf("step %d (%s) released %g of the 39Ar; a step must release something",
				i+1, name(s, i), s.Fraction)
		}
		if s.Age.Sigma <= 0 {
			return fmt.Errorf("step %d (%s) has an uncertainty of %g; a weight cannot be formed from it",
				i+1, name(s, i), s.Age.Sigma)
		}
		if !s.Age.Finite() {
			return fmt.Errorf("step %d (%s) has an apparent age of %v", i+1, name(s, i), s.Age.Val)
		}
		total += s.Fraction
	}
	if total <= 0 {
		return fmt.Errorf("the run released nothing")
	}
	return nil
}

// Mean is the weighted mean age of a set of steps together with its MSWD.
func Mean(steps []Step) (quant.Value, float64, error) {
	values := make([]quant.Value, 0, len(steps))
	for _, s := range steps {
		values = append(values, s.Age)
	}
	return quant.WeightedMean(values)
}

// Released is the share of the 39Ar a set of steps accounts for, as a fraction
// of everything the run released.
func Released(steps []Step, all []Step) float64 {
	total := 0.0
	for _, s := range all {
		total += s.Fraction
	}
	if total <= 0 {
		return 0
	}
	part := 0.0
	for _, s := range steps {
		part += s.Fraction
	}
	return part / total
}

// Find looks for the plateau in a run: the longest run of adjacent steps that
// all agree with their own weighted mean inside the tolerance and that between
// them release at least the required share of the 39Ar. Where two candidates are
// the same length the one that releases more gas wins, then the one with the
// tighter scatter, then the earlier one.
func Find(steps []Step) (Result, bool, error) {
	if err := Validate(steps); err != nil {
		return Result{}, false, err
	}
	best := Result{Total: len(steps)}
	found := false
	for start := 0; start+MinSteps <= len(steps); start++ {
		for end := start + MinSteps; end <= len(steps); end++ {
			window := steps[start:end]
			mean, mswd, err := Mean(window)
			if err != nil {
				return Result{}, false, err
			}
			if !agrees(window, mean) {
				continue
			}
			share := Released(window, steps)
			if share < MinFraction {
				continue
			}
			candidate := Result{
				First: start + 1, Last: end, Total: len(steps),
				Fraction: share, Age: mean, MSWD: mswd,
			}
			candidate.Steps = make([]Step, len(window))
			copy(candidate.Steps, window)
			if !found || better(candidate, best) {
				best = candidate
				found = true
			}
		}
	}
	if !found {
		return Result{Total: len(steps)}, false, nil
	}
	return best, true, nil
}

// agrees reports whether every step in a window sits inside the tolerance of the
// window's weighted mean.
func agrees(window []Step, mean quant.Value) bool {
	for _, s := range window {
		if !s.Age.Within(mean, Tolerance) {
			return false
		}
	}
	return true
}

// better ranks two plateau candidates.
func better(candidate, held Result) bool {
	if candidate.Span() != held.Span() {
		return candidate.Span() > held.Span()
	}
	if candidate.Fraction != held.Fraction {
		return candidate.Fraction > held.Fraction
	}
	if candidate.MSWD != held.MSWD {
		return candidate.MSWD < held.MSWD
	}
	return candidate.First < held.First
}

// TotalGasAge is the weighted mean of every step in the run, which is what an
// experiment with no plateau is sometimes quoted as. It is not an age of
// anything in particular and is reported only for comparison.
func TotalGasAge(steps []Step) (quant.Value, float64, error) {
	if err := Validate(steps); err != nil {
		return quant.Value{}, 0, err
	}
	return Mean(steps)
}

// Render prints a step-heating run and the plateau read from it.
func Render(steps []Step, result Result, ok bool) string {
	var b strings.Builder
	fmt.Fprintf(&b, "%-4s %-10s %10s %10s %14s %s\n",
		"step", "label", "39Ar %", "cum %", "age Ma", "in plateau")
	cum := 0.0
	total := 0.0
	for _, s := range steps {
		total += s.Fraction
	}
	for i, s := range steps {
		cum += s.Fraction
		mark := ""
		if ok && i+1 >= result.First && i+1 <= result.Last {
			mark = "yes"
		}
		fmt.Fprintf(&b, "%-4d %-10s %10.2f %10.2f %14s %s\n",
			i+1, name(s, i), 100*s.Fraction/total, 100*cum/total,
			s.Age.Scale(1e-6).String(), mark)
	}
	if !ok {
		fmt.Fprintf(&b, "no plateau: no run of %d or more adjacent steps agrees within %.0f sigma and releases %.0f%% of the 39Ar\n",
			MinSteps, Tolerance, 100*MinFraction)
		if mean, mswd, err := TotalGasAge(steps); err == nil {
			fmt.Fprintf(&b, "total gas age %s Ma, mswd %.3g (reported for comparison only)\n",
				mean.Scale(1e-6).String(), mswd)
		}
		return b.String()
	}
	fmt.Fprintf(&b, "plateau %s\n", result.String())
	return b.String()
}

func name(s Step, i int) string {
	if s.Label != "" {
		return s.Label
	}
	return fmt.Sprintf("#%d", i+1)
}
