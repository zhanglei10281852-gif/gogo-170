package report

import (
	"math"
	"strings"
	"testing"

	"isochron/internal/dataset"
	"isochron/internal/plateau"
	"isochron/internal/suite"
	"isochron/internal/york"
)

func fitted(t *testing.T, name string) (*suite.Suite, []york.Point, york.Fit) {
	t.Helper()
	held, err := dataset.Load(name)
	if err != nil {
		t.Fatalf("load %s: %v", name, err)
	}
	points := held.Fitted()
	fit, err := york.Line(points)
	if err != nil {
		t.Fatalf("fit %s: %v", name, err)
	}
	return held, points, fit
}

func TestIsochronReport(t *testing.T) {
	held, _, fit := fitted(t, "amitsoq")
	drawn := Isochron(held, fit)
	for _, want := range []string{
		"suite     Amitsoq gneiss",
		"about     six whole-rock analyses",
		"rubidium-strontium (87Rb -> 87Sr)",
		"half life 49610 Ma",
		"analyses  6 fitted of 6 rows",
		"slope     0.05157",
		"intercept 0.7005",
		"mswd",
		"consistent with a single isochron",
		"age       3599",
		"including lambda",
	} {
		if !strings.Contains(drawn, want) {
			t.Fatalf("the report says nothing about %q:\n%s", want, drawn)
		}
	}
}

func TestVerdictPutsAnMSWDInWords(t *testing.T) {
	for _, want := range []struct {
		mswd float64
		says string
	}{
		{0.05, "too generous"},
		{0.9, "consistent"},
		{1.0, "consistent"},
		{2.4, "consistent"},
		{5.0, "exceeds analytical error"},
		{40.0, "do not lie on one line"},
		{math.NaN(), "not a number"},
	} {
		if got := Verdict(want.mswd); !strings.Contains(got, want.says) {
			t.Fatalf("an mswd of %g reads %q, want it to mention %q", want.mswd, got, want.says)
		}
	}
}

func TestResidualsTable(t *testing.T) {
	_, points, fit := fitted(t, "amitsoq")
	drawn := Residuals(points, fit)
	lines := strings.Split(strings.TrimRight(drawn, "\n"), "\n")
	if len(lines) != 7 {
		t.Fatalf("the table has %d lines:\n%s", len(lines), drawn)
	}
	if !strings.Contains(lines[0], "sigmas") {
		t.Fatalf("the heading reads %q", lines[0])
	}
	for i, label := range []string{"AG-1", "AG-2", "AG-3", "AG-4", "AG-5", "AG-6"} {
		if !strings.HasPrefix(lines[i+1], label) {
			t.Fatalf("line %d reads %q, want it to start with %s", i+1, lines[i+1], label)
		}
	}
	// A shorter fit than the point list stops rather than reaching past the end.
	short := fit
	short.Residuals = fit.Residuals[:2]
	if got := strings.Count(Residuals(points, short), "\n"); got != 3 {
		t.Fatalf("a two-residual fit printed %d lines", got)
	}
}

func TestCompareTwoFits(t *testing.T) {
	held, points, before := fitted(t, "basalt")
	worst, _ := before.Worst(points)
	if worst < 0 {
		t.Fatalf("no worst analysis")
	}
	dropped := points[worst].Label
	kept := make([]york.Point, 0, len(points)-1)
	for i, p := range points {
		if i == worst {
			continue
		}
		kept = append(kept, p)
	}
	after, err := york.Line(kept)
	if err != nil {
		t.Fatalf("fit without %s: %v", dropped, err)
	}
	drawn := Compare(held, before, after, dropped)
	for _, want := range []string{
		"all analyses", "without BS-4", "analyses", "slope", "mswd",
		"age with all analyses", "age without BS-4",
	} {
		if !strings.Contains(drawn, want) {
			t.Fatalf("the comparison says nothing about %q:\n%s", want, drawn)
		}
	}
	if before.MSWD <= after.MSWD {
		t.Fatalf("dropping the outlier should tighten the fit: %g then %g", before.MSWD, after.MSWD)
	}
}

func TestPlateauReport(t *testing.T) {
	held, err := dataset.Load("stepheat")
	if err != nil {
		t.Fatalf("load: %v", err)
	}
	steps := held.Steps()
	result, ok, err := plateau.Find(steps)
	if err != nil || !ok {
		t.Fatalf("Find: ok=%v err=%v", ok, err)
	}
	drawn := Plateau(held, steps, result, ok)
	for _, want := range []string{
		"run       Hercynian muscovite",
		"rule      3 or more adjacent steps",
		"in plateau",
		"plateau steps 4-9 of 12",
		"mswd",
		"consistent with a single isochron",
	} {
		if !strings.Contains(drawn, want) {
			t.Fatalf("the report says nothing about %q:\n%s", want, drawn)
		}
	}
}

func TestPlateauReportOnADisturbedRun(t *testing.T) {
	held, err := dataset.Load("disturbed")
	if err != nil {
		t.Fatalf("load: %v", err)
	}
	steps := held.Steps()
	result, ok, err := plateau.Find(steps)
	if err != nil {
		t.Fatalf("Find: %v", err)
	}
	if ok {
		t.Fatalf("this run has no plateau")
	}
	drawn := Plateau(held, steps, result, ok)
	if !strings.Contains(drawn, "no plateau") {
		t.Fatalf("the report should say so:\n%s", drawn)
	}
	if strings.Contains(drawn, "plateau steps") {
		t.Fatalf("the report should not name a plateau:\n%s", drawn)
	}
}
