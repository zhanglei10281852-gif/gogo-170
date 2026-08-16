package dataset

import (
	"strings"
	"testing"

	"isochron/internal/suite"
	"isochron/internal/york"
)

func TestEveryShippedTableParses(t *testing.T) {
	names := Names()
	if len(names) < 6 {
		t.Fatalf("the tool ships %d tables", len(names))
	}
	for i := 1; i < len(names); i++ {
		if names[i] <= names[i-1] {
			t.Fatalf("the names come out as %s then %s", names[i-1], names[i])
		}
	}
	for _, name := range names {
		held, err := Load(name)
		if err != nil {
			t.Fatalf("%s: %v", name, err)
		}
		if held.Count() == 0 || held.Name == "" || held.About == "" {
			t.Fatalf("%s read as %+v with %d rows", name, held.Kind, held.Count())
		}
		if held.Kind == suite.Isochron && held.System == "" {
			t.Fatalf("%s is an isochron table with no decay system named", name)
		}
	}
	if len(All()) != len(names) {
		t.Fatalf("%d tables for %d names", len(All()), len(names))
	}
	if _, ok := Of(" AMITSOQ "); !ok {
		t.Fatalf("a name should be looked up without regard to case or spacing")
	}
	if _, ok := Of("nothing"); ok {
		t.Fatalf("nothing is not a shipped table")
	}
	if _, err := Load("nothing"); err == nil {
		t.Fatalf("loading a table that is not shipped should be refused")
	}
}

func TestTheCleanIsochronTablesFit(t *testing.T) {
	for _, want := range []struct {
		name   string
		rows   int
		slope  float64
		mswdTo float64
	}{
		{"amitsoq", 6, 0.0516, 2.5},
		{"chondrite", 5, 0.0302, 2.5},
		{"galena", 5, 0.5202, 2.5},
		{"lace", 5, 0.0513, 2.5},
	} {
		held, err := Load(want.name)
		if err != nil {
			t.Fatalf("%s: %v", want.name, err)
		}
		if held.Count() != want.rows {
			t.Fatalf("%s has %d rows, want %d", want.name, held.Count(), want.rows)
		}
		fit, err := york.Line(held.Fitted())
		if err != nil {
			t.Fatalf("%s: %v", want.name, err)
		}
		if diff := fit.Slope - want.slope; diff > 0.001 || diff < -0.001 {
			t.Fatalf("%s: slope %.6g, want about %g", want.name, fit.Slope, want.slope)
		}
		if fit.MSWD > want.mswdTo {
			t.Fatalf("%s: mswd %g, want at most %g", want.name, fit.MSWD, want.mswdTo)
		}
	}
}

func TestTheBasaltTableCarriesOneOutlier(t *testing.T) {
	held, err := Load("basalt")
	if err != nil {
		t.Fatalf("load: %v", err)
	}
	points := held.Fitted()
	fit, err := york.Line(points)
	if err != nil {
		t.Fatalf("fit: %v", err)
	}
	if fit.MSWD < 5 {
		t.Fatalf("mswd=%g, want it well above one", fit.MSWD)
	}
	worst, sigmas := fit.Worst(points)
	if worst < 0 || points[worst].Label != "BS-4" {
		t.Fatalf("the worst analysis is %d", worst)
	}
	if sigmas < 4 {
		t.Fatalf("BS-4 sits %g sigma out", sigmas)
	}
}

func TestTheBlankRunTableCannotBeFitted(t *testing.T) {
	held, err := Load("blankrun")
	if err != nil {
		t.Fatalf("load: %v", err)
	}
	// The table reads without complaint; it is the fit that has to refuse it.
	if held.Count() != 5 {
		t.Fatalf("count=%d, want 5", held.Count())
	}
	if _, err := york.Line(held.Fitted()); err == nil {
		t.Fatalf("a table with a zero uncertainty should not fit")
	}
}

func TestTheStepHeatingTablesRead(t *testing.T) {
	for _, want := range []struct {
		name  string
		steps int
	}{
		{"stepheat", 12},
		{"lateplateau", 9},
		{"disturbed", 7},
	} {
		held, err := Load(want.name)
		if err != nil {
			t.Fatalf("%s: %v", want.name, err)
		}
		if held.Kind != suite.StepHeat {
			t.Fatalf("%s read as %s", want.name, held.Kind)
		}
		if held.Count() != want.steps {
			t.Fatalf("%s has %d steps, want %d", want.name, held.Count(), want.steps)
		}
		total := 0.0
		for _, step := range held.Steps() {
			total += step.Fraction
		}
		if diff := total - 1.0; diff > 1e-9 || diff < -1e-9 {
			t.Fatalf("%s releases %g of the 39Ar altogether", want.name, total)
		}
	}
}

func TestRenderListsEveryTable(t *testing.T) {
	drawn := Render()
	for _, name := range Names() {
		if !strings.Contains(drawn, name) {
			t.Fatalf("the list says nothing about %q:\n%s", name, drawn)
		}
	}
}
