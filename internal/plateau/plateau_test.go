package plateau

import (
	"math"
	"strings"
	"testing"

	"isochron/internal/quant"
)

// run builds a step-heating run from parallel lists, with ages and
// uncertainties given in Ma.
func run(labels []string, pct, ageMa, sigmaMa []float64) []Step {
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

// middle is a twelve-step run whose plateau sits in the middle of the release.
func middle() []Step {
	return run(
		[]string{"550C", "650C", "720C", "790C", "850C", "910C", "970C", "1030C", "1090C", "1150C", "1250C", "fuse"},
		[]float64{2.1, 3.4, 5.2, 9.8, 13.1, 15.6, 14.2, 11.7, 8.4, 6.1, 5.9, 4.5},
		[]float64{289.4, 302.1, 306.0, 316.2, 320.4, 317.1, 319.6, 317.4, 320.8, 327.8, 341.2, 358.6},
		[]float64{6.8, 4.9, 3.0, 2.4, 2.1, 1.9, 2.0, 2.2, 2.6, 3.4, 4.7, 6.1},
	)
}

func TestPlateauInTheMiddleOfARun(t *testing.T) {
	steps := middle()
	result, ok, err := Find(steps)
	if err != nil {
		t.Fatalf("Find: %v", err)
	}
	if !ok {
		t.Fatalf("this run has a plateau")
	}
	if result.First != 4 || result.Last != 9 || result.Span() != 6 {
		t.Fatalf("plateau is steps %d-%d (%d steps), want 4-9", result.First, result.Last, result.Span())
	}
	if result.Total != 12 {
		t.Fatalf("total=%d, want 12", result.Total)
	}
	if math.Abs(result.Fraction-0.728) > 1e-9 {
		t.Fatalf("fraction=%g, want 0.728", result.Fraction)
	}
	if got := result.Age.Val / 1e6; math.Abs(got-318.52) > 0.05 {
		t.Fatalf("age=%g Ma, want about 318.52", got)
	}
	if got := result.Age.Sigma / 1e6; math.Abs(got-0.88) > 0.02 {
		t.Fatalf("age uncertainty=%g Ma, want about 0.88", got)
	}
	if result.MSWD < 0.5 || result.MSWD > 1.0 {
		t.Fatalf("mswd=%g, want it near one", result.MSWD)
	}
	// The steps handed back are the ones inside the plateau, in run order.
	if len(result.Steps) != 6 || result.Steps[0].Label != "790C" || result.Steps[5].Label != "1090C" {
		t.Fatalf("plateau steps are %+v", result.Steps)
	}
	if got := result.String(); !strings.Contains(got, "steps 4-9 of 12") {
		t.Fatalf("printed %q", got)
	}
}

func TestStepsOutsideThePlateauAreLeftOut(t *testing.T) {
	steps := middle()
	result, ok, _ := Find(steps)
	if !ok {
		t.Fatalf("this run has a plateau")
	}
	mean, _, err := Mean(result.Steps)
	if err != nil {
		t.Fatalf("Mean: %v", err)
	}
	// The low-temperature step below the plateau and the excess-argon step above
	// it both sit outside the tolerance, which is why they are not in it.
	for _, i := range []int{2, 9} {
		if steps[i].Age.Within(mean, Tolerance) {
			t.Fatalf("step %d at %g Ma agrees with the plateau mean and should have joined it",
				i+1, steps[i].Age.Val/1e6)
		}
	}
	// The steps that are in it all agree.
	for i := result.First - 1; i < result.Last; i++ {
		if !steps[i].Age.Within(mean, Tolerance) {
			t.Fatalf("step %d is in the plateau but does not agree with its mean", i+1)
		}
	}
}

func TestARunWithNoPlateau(t *testing.T) {
	steps := run(
		[]string{"600C", "700C", "800C", "880C", "950C", "1050C", "fuse"},
		[]float64{8.4, 12.7, 16.2, 18.1, 17.4, 15.0, 12.2},
		[]float64{102.6, 118.4, 134.9, 151.2, 168.8, 186.1, 204.7},
		[]float64{2.1, 1.8, 1.6, 1.5, 1.6, 1.9, 2.4},
	)
	result, ok, err := Find(steps)
	if err != nil {
		t.Fatalf("Find: %v", err)
	}
	if ok {
		t.Fatalf("a staircase has no plateau, got %+v", result)
	}
	if result.Total != 7 || result.Span() != 0 {
		t.Fatalf("result=%+v", result)
	}
	// The total gas age is still available for comparison, and its scatter says
	// plainly that it means nothing.
	mean, mswd, err := TotalGasAge(steps)
	if err != nil {
		t.Fatalf("TotalGasAge: %v", err)
	}
	if mean.Val <= 0 || mswd < 50 {
		t.Fatalf("total gas age %v with mswd %g", mean, mswd)
	}
	drawn := Render(steps, result, ok)
	if !strings.Contains(drawn, "no plateau") || !strings.Contains(drawn, "total gas age") {
		t.Fatalf("printed:\n%s", drawn)
	}
}

func TestAPlateauMustReleaseEnoughGas(t *testing.T) {
	// Four steps agree perfectly but between them release only 30% of the gas, so
	// there is no plateau; the rest of the run is a staircase.
	steps := run(
		[]string{"a", "b", "c", "d", "e", "f"},
		[]float64{7.5, 7.5, 7.5, 7.5, 35.0, 35.0},
		[]float64{200.0, 200.4, 199.6, 200.2, 260.0, 320.0},
		[]float64{2.0, 2.0, 2.0, 2.0, 2.0, 2.0},
	)
	if _, ok, err := Find(steps); ok || err != nil {
		t.Fatalf("30%% of the gas is not a plateau: ok=%v err=%v", ok, err)
	}
	if got := Released(steps[:4], steps); math.Abs(got-0.30) > 1e-9 {
		t.Fatalf("released=%g, want 0.30", got)
	}
}

func TestAPlateauMustBeLongEnough(t *testing.T) {
	// Two adjacent steps carry 80% of the gas and agree, but two steps are not a
	// plateau however much gas they hold.
	steps := run(
		[]string{"a", "b", "c", "d"},
		[]float64{40.0, 40.0, 10.0, 10.0},
		[]float64{300.0, 300.5, 260.0, 340.0},
		[]float64{2.0, 2.0, 2.0, 2.0},
	)
	if _, ok, _ := Find(steps); ok {
		t.Fatalf("two steps are not a plateau")
	}
	if MinSteps != 3 {
		t.Fatalf("MinSteps=%d", MinSteps)
	}
	// Three steps carrying enough gas are.
	three := run(
		[]string{"a", "b", "c", "d"},
		[]float64{30.0, 30.0, 30.0, 10.0},
		[]float64{300.0, 300.5, 299.7, 360.0},
		[]float64{2.0, 2.0, 2.0, 2.0},
	)
	result, ok, err := Find(three)
	if err != nil || !ok {
		t.Fatalf("three agreeing steps with 90%% of the gas: ok=%v err=%v", ok, err)
	}
	if result.First != 1 || result.Last != 3 {
		t.Fatalf("plateau is steps %d-%d, want 1-3", result.First, result.Last)
	}
}

func TestMeanOfEqualStepsIsTheirAverage(t *testing.T) {
	steps := run(
		[]string{"a", "b", "c", "d"},
		[]float64{25, 25, 25, 25},
		[]float64{100, 102, 104, 106},
		[]float64{2, 2, 2, 2},
	)
	mean, mswd, err := Mean(steps)
	if err != nil {
		t.Fatalf("Mean: %v", err)
	}
	if got := mean.Val / 1e6; math.Abs(got-103) > 1e-9 {
		t.Fatalf("mean=%g Ma, want 103", got)
	}
	if got := mean.Sigma / 1e6; math.Abs(got-1) > 1e-9 {
		t.Fatalf("uncertainty=%g Ma, want 1", got)
	}
	if mswd <= 0 {
		t.Fatalf("mswd=%g", mswd)
	}
}

func TestRunsThatAreRefused(t *testing.T) {
	if err := Validate(nil); err == nil {
		t.Fatalf("an empty run should be refused")
	}
	bad := run([]string{"a", "b", "c"}, []float64{40, 40, 20}, []float64{100, 101, 102}, []float64{2, 2, 2})
	bad[1].Fraction = 0
	if err := Validate(bad); err == nil {
		t.Fatalf("a step that released nothing should be refused")
	}
	zero := run([]string{"a", "b", "c"}, []float64{40, 40, 20}, []float64{100, 101, 102}, []float64{2, 0, 2})
	if err := Validate(zero); err == nil {
		t.Fatalf("a step with no uncertainty should be refused")
	}
	if _, _, err := Find(zero); err == nil {
		t.Fatalf("Find should refuse the same runs Validate does")
	}
	nan := run([]string{"a", "b", "c"}, []float64{40, 40, 20}, []float64{100, 101, 102}, []float64{2, 2, 2})
	nan[2].Age = quant.New(math.NaN(), 1e6)
	if err := Validate(nan); err == nil {
		t.Fatalf("a step with no apparent age should be refused")
	}
	if got := Released(nil, nil); got != 0 {
		t.Fatalf("released=%g for an empty run", got)
	}
}

func TestRenderMarksThePlateauSteps(t *testing.T) {
	steps := middle()
	result, ok, _ := Find(steps)
	drawn := Render(steps, result, ok)
	lines := strings.Split(strings.TrimRight(drawn, "\n"), "\n")
	if len(lines) != 14 {
		t.Fatalf("the table has %d lines:\n%s", len(lines), drawn)
	}
	for i := 4; i <= 9; i++ {
		if !strings.HasSuffix(lines[i], "yes") {
			t.Fatalf("line %d should be marked as in the plateau: %q", i, lines[i])
		}
	}
	for _, i := range []int{1, 2, 3, 10, 11, 12} {
		if strings.HasSuffix(lines[i], "yes") {
			t.Fatalf("line %d should not be marked: %q", i, lines[i])
		}
	}
	if !strings.Contains(lines[13], "plateau steps 4-9") {
		t.Fatalf("the summary reads %q", lines[13])
	}
}
