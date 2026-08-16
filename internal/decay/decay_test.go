package decay

import (
	"math"
	"strings"
	"testing"
)

func TestTableLookup(t *testing.T) {
	for _, code := range Codes() {
		system := Of(code)
		if system == nil {
			t.Fatalf("%s is listed but cannot be looked up", code)
		}
		if system.Code != code || system.Name == "" || system.Parent == "" ||
			system.Daughter == "" || system.Axes == "" {
			t.Fatalf("%s is incomplete: %+v", code, system)
		}
		if system.Lambda <= 0 || system.LambdaErr <= 0 {
			t.Fatalf("%s has lambda %g +/- %g", code, system.Lambda, system.LambdaErr)
		}
		if !Known(code) {
			t.Fatalf("%s should be known", code)
		}
	}
	if got := Of(" RB-SR "); got == nil || got.Code != "rb-sr" {
		t.Fatalf("a code should be read without regard to case or spacing, got %+v", got)
	}
	if Of("la-ce") != nil || Known("la-ce") {
		t.Fatalf("la-ce is not tabulated and must answer with nothing")
	}
	if Of("") != nil {
		t.Fatalf("an empty code must answer with nothing")
	}
	if len(All()) != len(Codes()) {
		t.Fatalf("%d systems for %d codes", len(All()), len(Codes()))
	}
	// The value handed out is the caller's own copy.
	held := Of("rb-sr")
	held.Lambda = 1
	if Of("rb-sr").Lambda == 1 {
		t.Fatalf("writing into a looked-up system changed the table")
	}
}

func TestHalfLifeFollowsFromLambda(t *testing.T) {
	for _, s := range All() {
		want := math.Ln2 / s.Lambda
		if math.Abs(s.HalfLife()-want) > 1e-6*want {
			t.Fatalf("%s: half life %g, want %g", s.Code, s.HalfLife(), want)
		}
		// A parent is half gone after one half life.
		if left := s.Elapsed(s.HalfLife()); math.Abs(left-0.5) > 1e-12 {
			t.Fatalf("%s: %g of the parent is left after one half life", s.Code, left)
		}
		if left := s.Elapsed(0); left != 1 {
			t.Fatalf("%s: %g of the parent is left at zero years", s.Code, left)
		}
	}
	rbsr := Of("rb-sr")
	// ln2 / 1.3972e-11 is 49.61 Ga
	if got := Ga(rbsr.HalfLife()); math.Abs(got-49.61) > 0.01 {
		t.Fatalf("the Rb-Sr half life is %g Ga, want 49.61", got)
	}
}

func TestAgeAndSlopeAreInverses(t *testing.T) {
	for _, s := range All() {
		for _, ageMa := range []float64{1, 10, 100, 1000, 2500, 4560} {
			years := ageMa * 1e6
			slope := s.SlopeFromAge(years)
			back, err := s.AgeFromSlope(slope)
			if err != nil {
				t.Fatalf("%s at %g Ma: %v", s.Code, ageMa, err)
			}
			if math.Abs(back-years) > 1e-6*years {
				t.Fatalf("%s: %g Ma became a slope of %g and came back as %g Ma",
					s.Code, ageMa, slope, Ma(back))
			}
		}
	}
}

func TestAgeIsTheLogarithmNotTheSlope(t *testing.T) {
	s := Of("rb-sr")
	// A slope of 0.0516 is 3.599 Ga. Reading the slope as though it were the
	// exponent gives 3.693 Ga, which is 94 Ma too old; that difference is the
	// whole reason the logarithm is there.
	age, err := s.AgeFromSlope(0.05157103)
	if err != nil {
		t.Fatalf("AgeFromSlope: %v", err)
	}
	if got := Ma(age); math.Abs(got-3599.0) > 1 {
		t.Fatalf("age=%g Ma, want 3599", got)
	}
	linear := Ma(0.05157103 / s.Lambda)
	if math.Abs(linear-3690.4) > 2 {
		t.Fatalf("the linear reading is %g Ma, want about 3690", linear)
	}
	if linear-Ma(age) < 50 {
		t.Fatalf("the two readings differ by only %g Ma", linear-Ma(age))
	}

	// The two agree for a young rock, which is why the mistake hides.
	young, err := s.AgeFromSlope(1e-5)
	if err != nil {
		t.Fatalf("AgeFromSlope: %v", err)
	}
	if math.Abs(Ma(young)-Ma(1e-5/s.Lambda)) > 0.01 {
		t.Fatalf("young ages should agree: %g and %g", Ma(young), Ma(1e-5/s.Lambda))
	}
}

func TestAgesThatCannotBeRead(t *testing.T) {
	s := Of("rb-sr")
	for _, slope := range []float64{-1, -1.5, math.NaN()} {
		if _, err := s.AgeFromSlope(slope); err == nil {
			t.Fatalf("a slope of %g should not give an age", slope)
		}
	}
	// A negative slope above minus one is a negative age, which is a real answer
	// for a sample with excess daughter and must not be refused.
	if age, err := s.AgeFromSlope(-0.001); err != nil || age >= 0 {
		t.Fatalf("a slope of -0.001 gave %g and %v", age, err)
	}
}

func TestAgeUncertaintyPropagation(t *testing.T) {
	s := Of("rb-sr")
	slope, slopeErr := 0.05157103, 2.959e-5
	// d(age)/d(slope) is 1/((1+m)*lambda)
	want := slopeErr / ((1 + slope) * s.Lambda)
	if got := s.AgeError(slope, slopeErr); math.Abs(got-want) > 1e-6*want {
		t.Fatalf("age error %g, want %g", got, want)
	}
	if got := Ma(s.AgeError(slope, slopeErr)); math.Abs(got-2.01) > 0.05 {
		t.Fatalf("age error %g Ma, want about 2.01", got)
	}
	// Including the decay constant can only widen the interval.
	both := s.AgeErrorWithLambda(slope, slopeErr)
	if both <= s.AgeError(slope, slopeErr) {
		t.Fatalf("with lambda %g, without %g", both, s.AgeError(slope, slopeErr))
	}
	if math.Abs(s.AgeError(slope, -slopeErr)-want) > 1e-6*want {
		t.Fatalf("the sign of the slope uncertainty should not matter")
	}
	if !math.IsNaN(s.AgeError(-2, 0.1)) || !math.IsNaN(s.AgeErrorWithLambda(-2, 0.1)) {
		t.Fatalf("an impossible slope should not produce an uncertainty")
	}
}

func TestUnitsAndRendering(t *testing.T) {
	if Ga(4.56e9) != 4.56 {
		t.Fatalf("Ga=%g", Ga(4.56e9))
	}
	if Ma(2.7e9) != 2700 {
		t.Fatalf("Ma=%g", Ma(2.7e9))
	}
	drawn := Render()
	for _, want := range []string{"rb-sr", "rubidium-strontium", "87Rb/86Sr", "lambda /yr"} {
		if !strings.Contains(drawn, want) {
			t.Fatalf("the table says nothing about %q:\n%s", want, drawn)
		}
	}
	if got := Of("sm-nd").String(); !strings.Contains(got, "samarium-neodymium") {
		t.Fatalf("printed %q", got)
	}
}
