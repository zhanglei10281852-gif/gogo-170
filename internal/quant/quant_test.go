package quant

import (
	"math"
	"strings"
	"testing"
)

func TestNewFoldsASignedUncertainty(t *testing.T) {
	if got := New(1.5, -0.25); got.Sigma != 0.25 {
		t.Fatalf("sigma=%g, want 0.25", got.Sigma)
	}
	if got := Exact(3); got.Sigma != 0 {
		t.Fatalf("an exact value has sigma %g", got.Sigma)
	}
}

func TestRelAndPercent(t *testing.T) {
	v := New(2, 0.05)
	if math.Abs(v.Rel()-0.025) > 1e-15 {
		t.Fatalf("rel=%g, want 0.025", v.Rel())
	}
	if math.Abs(v.Percent()-2.5) > 1e-13 {
		t.Fatalf("percent=%g, want 2.5", v.Percent())
	}
	if got := New(0, 0.1).Rel(); got != 0 {
		t.Fatalf("a value of zero has relative uncertainty %g", got)
	}
}

func TestPropagation(t *testing.T) {
	a := New(10, 0.3)
	b := New(4, 0.4)

	sum := a.Add(b)
	if sum.Val != 14 || math.Abs(sum.Sigma-0.5) > 1e-15 {
		t.Fatalf("sum=%+v, want 14 +/- 0.5", sum)
	}
	diff := a.Sub(b)
	if diff.Val != 6 || math.Abs(diff.Sigma-0.5) > 1e-15 {
		t.Fatalf("difference=%+v, want 6 +/- 0.5", diff)
	}
	product := a.Mul(b)
	// relative uncertainties 3% and 10% add in quadrature to 10.44%
	if product.Val != 40 || math.Abs(product.Sigma-40*math.Hypot(0.03, 0.1)) > 1e-13 {
		t.Fatalf("product=%+v", product)
	}
	quotient := a.Div(b)
	if quotient.Val != 2.5 || math.Abs(quotient.Sigma-2.5*math.Hypot(0.03, 0.1)) > 1e-14 {
		t.Fatalf("quotient=%+v", quotient)
	}
	if got := a.Div(Exact(0)); got.Finite() {
		t.Fatalf("dividing by zero gave %+v", got)
	}
	scaled := a.Scale(-3)
	if scaled.Val != -30 || math.Abs(scaled.Sigma-0.9) > 1e-14 {
		t.Fatalf("scaled=%+v, want -30 +/- 0.9", scaled)
	}
}

func TestLog1p(t *testing.T) {
	v := New(0.05, 0.001)
	got := v.Log1p()
	if math.Abs(got.Val-math.Log1p(0.05)) > 1e-15 {
		t.Fatalf("value=%g", got.Val)
	}
	// d/dm ln(1+m) = 1/(1+m), so the uncertainty shrinks by 1/1.05
	if math.Abs(got.Sigma-0.001/1.05) > 1e-18 {
		t.Fatalf("sigma=%g, want %g", got.Sigma, 0.001/1.05)
	}
	if New(-1, 0.1).Log1p().Finite() {
		t.Fatalf("the logarithm of zero should not be reported as a number")
	}
}

func TestFiniteAndWithin(t *testing.T) {
	if !New(1, 0.1).Finite() {
		t.Fatalf("an ordinary measurement is finite")
	}
	for _, bad := range []Value{
		{Val: math.NaN(), Sigma: 1},
		{Val: 1, Sigma: math.NaN()},
		{Val: math.Inf(1), Sigma: 1},
		{Val: 1, Sigma: math.Inf(1)},
	} {
		if bad.Finite() {
			t.Fatalf("%+v should not be finite", bad)
		}
	}
	a := New(100, 3)
	b := New(106, 4)
	// combined sigma is 5, so they agree inside two sigma but not inside one
	if !a.Within(b, 2) {
		t.Fatalf("%v and %v agree within 2 sigma", a, b)
	}
	if a.Within(b, 1) {
		t.Fatalf("%v and %v do not agree within 1 sigma", a, b)
	}
	if !Exact(7).Within(Exact(7), 0) {
		t.Fatalf("two identical exact values agree")
	}
	if Exact(7).Within(Exact(8), 5) {
		t.Fatalf("two different exact values never agree")
	}
}

func TestStringShowsTheDigitsThatMeanSomething(t *testing.T) {
	if got := New(0.703125, 0.00004).String(); got != "0.703125 +/- 0.000040" {
		t.Fatalf("printed %q", got)
	}
	if got := New(318.52, 0.88).String(); got != "318.52 +/- 0.88" {
		t.Fatalf("printed %q", got)
	}
	if got := New(3599, 2).Round(); got != "3599.0" {
		t.Fatalf("printed %q", got)
	}
	if got := New(math.NaN(), 1).String(); !strings.Contains(got, "NaN") {
		t.Fatalf("printed %q", got)
	}
}

func TestWeightedMean(t *testing.T) {
	// Equal uncertainties give the arithmetic mean and shrink the uncertainty by
	// the square root of the count.
	equal := []Value{New(10, 2), New(12, 2), New(14, 2), New(16, 2)}
	mean, mswd, err := WeightedMean(equal)
	if err != nil {
		t.Fatalf("WeightedMean: %v", err)
	}
	if math.Abs(mean.Val-13) > 1e-12 {
		t.Fatalf("mean=%g, want 13", mean.Val)
	}
	if math.Abs(mean.Sigma-1) > 1e-12 {
		t.Fatalf("sigma=%g, want 1", mean.Sigma)
	}
	// deviations of -3, -1, 1, 3 over sigma 2 give a chi-square of 5
	if math.Abs(mswd-5.0/3.0) > 1e-12 {
		t.Fatalf("mswd=%g, want %g", mswd, 5.0/3.0)
	}

	// A tighter measurement pulls the mean towards itself.
	pulled, _, err := WeightedMean([]Value{New(100, 10), New(110, 1)})
	if err != nil {
		t.Fatalf("WeightedMean: %v", err)
	}
	if pulled.Val < 109 {
		t.Fatalf("mean=%g, want it close to the tighter value", pulled.Val)
	}

	// One value has nothing to scatter about.
	single, mswd, err := WeightedMean([]Value{New(5, 0.5)})
	if err != nil || single.Val != 5 || single.Sigma != 0.5 || mswd != 0 {
		t.Fatalf("single=%+v mswd=%g err=%v", single, mswd, err)
	}

	if _, _, err := WeightedMean(nil); err == nil {
		t.Fatalf("an empty mean should be refused")
	}
	if _, _, err := WeightedMean([]Value{New(1, 1), New(2, 0)}); err == nil {
		t.Fatalf("a zero uncertainty carries no weight and should be refused")
	}
}
