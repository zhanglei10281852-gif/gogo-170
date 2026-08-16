package plateau

import (
	"math"
	"testing"

	"isochron/internal/quant"
)

func heating(labels []string, pct, ageMa, sigmaMa []float64) []Step {
	out := make([]Step, 0, len(labels))
	for i := range labels {
		out = append(out, Step{
			Label:    labels[i],
			Fraction: pct[i] / 100,
			Age:      quant.New(ageMa[i]*1e6, sigmaMa[i]*1e6),
		})
	}
	return out
}

// TestAPlateauMayRunToTheLastStep covers the end of a step-heating experiment.
// The run finishes by fusing the sample, and a well behaved sample often keeps
// giving the same age right through that last step: the plateau then ends where
// the experiment ends. Leaving the fusion step out of it discards real gas,
// widens the reported uncertainty and moves the age, all without any sign that
// anything was left out.
func TestAPlateauMayRunToTheLastStep(t *testing.T) {
	steps := heating(
		[]string{"600C", "700C", "800C", "880C", "950C", "1020C", "1090C", "1170C", "fuse"},
		[]float64{3.2, 5.8, 8.1, 10.4, 15.7, 18.3, 16.9, 12.4, 9.2},
		[]float64{412.6, 437.2, 455.9, 468.3, 478.2, 481.9, 479.1, 482.3, 477.9},
		[]float64{7.1, 5.2, 4.0, 3.1, 2.2, 2.0, 2.1, 2.5, 3.0},
	)
	result, ok, err := Find(steps)
	if err != nil {
		t.Fatalf("Find: %v", err)
	}
	if !ok {
		t.Fatalf("this run has a plateau")
	}
	if result.First != 5 || result.Last != 9 {
		t.Fatalf("the plateau is steps %d-%d, want 5-9", result.First, result.Last)
	}
	if result.Last != len(steps) {
		t.Fatalf("the plateau ends at step %d of %d", result.Last, len(steps))
	}
	if result.Span() != 5 {
		t.Fatalf("the plateau spans %d steps, want 5", result.Span())
	}
	if last := result.Steps[len(result.Steps)-1]; last.Label != "fuse" {
		t.Fatalf("the last plateau step is %s, want the fusion step", last.Label)
	}
	if math.Abs(result.Fraction-0.725) > 1e-9 {
		t.Fatalf("the plateau holds %.4f of the 39Ar, want 0.7250", result.Fraction)
	}
	if got := result.Age.Val / 1e6; math.Abs(got-480.03) > 0.1 {
		t.Fatalf("age=%.6g Ma, want about 480.03", got)
	}
	if got := result.Age.Sigma / 1e6; math.Abs(got-1.023) > 0.02 {
		t.Fatalf("age uncertainty=%.4g Ma, want about 1.02", got)
	}
	if result.MSWD < 0.4 || result.MSWD > 1.4 {
		t.Fatalf("mswd=%.4g, want it near one", result.MSWD)
	}

	// The step below the plateau really is outside it, so the plateau starts where
	// it says it does rather than being cut short at the other end.
	mean, _, err := Mean(result.Steps)
	if err != nil {
		t.Fatalf("Mean: %v", err)
	}
	if steps[3].Age.Within(mean, Tolerance) {
		t.Fatalf("the 880C step agrees with the plateau mean and should have joined it")
	}

	// A run that is one plateau from beginning to end is the limiting case.
	whole := heating(
		[]string{"a", "b", "c", "d"},
		[]float64{22.0, 26.0, 28.0, 24.0},
		[]float64{100.4, 99.6, 100.2, 99.8},
		[]float64{1.5, 1.4, 1.6, 1.5},
	)
	result, ok, err = Find(whole)
	if err != nil || !ok {
		t.Fatalf("a run that agrees throughout: ok=%v err=%v", ok, err)
	}
	if result.First != 1 || result.Last != 4 || result.Span() != 4 {
		t.Fatalf("the plateau is steps %d-%d, want 1-4", result.First, result.Last)
	}
	if math.Abs(result.Fraction-1.0) > 1e-9 {
		t.Fatalf("the plateau holds %.4f of the 39Ar, want all of it", result.Fraction)
	}

	// So is the shortest possible plateau sitting at the very end of a run.
	tail := heating(
		[]string{"a", "b", "c", "d", "e"},
		[]float64{8.0, 9.0, 26.0, 29.0, 28.0},
		[]float64{140.0, 175.0, 210.4, 209.6, 210.2},
		[]float64{2.0, 2.0, 1.8, 1.7, 1.9},
	)
	result, ok, err = Find(tail)
	if err != nil || !ok {
		t.Fatalf("a plateau in the last three steps: ok=%v err=%v", ok, err)
	}
	if result.First != 3 || result.Last != 5 {
		t.Fatalf("the plateau is steps %d-%d, want 3-5", result.First, result.Last)
	}
	if math.Abs(result.Fraction-0.83) > 1e-9 {
		t.Fatalf("the plateau holds %.4f of the 39Ar, want 0.8300", result.Fraction)
	}

	// A plateau in the middle of a run is still found where it is.
	middleRun := heating(
		[]string{"1", "2", "3", "4", "5", "6"},
		[]float64{6.0, 8.0, 26.0, 28.0, 24.0, 8.0},
		[]float64{280.0, 300.0, 318.4, 317.6, 318.9, 345.0},
		[]float64{5.0, 4.0, 2.2, 2.0, 2.1, 4.5},
	)
	result, ok, err = Find(middleRun)
	if err != nil || !ok {
		t.Fatalf("a plateau in the middle: ok=%v err=%v", ok, err)
	}
	if result.First != 3 || result.Last != 5 {
		t.Fatalf("the plateau is steps %d-%d, want 3-5", result.First, result.Last)
	}
}
