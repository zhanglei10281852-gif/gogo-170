// Package quant holds a measured quantity: a value with the one-sigma
// uncertainty that goes with it.
//
// Nothing in geochronology is a bare number. An isotope ratio is a value and an
// uncertainty, an age is a value and an uncertainty, and every step that turns
// one into the other has to carry the uncertainty along. Keeping the pair
// together in one type means the propagation rules are written down once,
// instead of once per call site.
package quant

import (
	"fmt"
	"math"
	"strings"
)

// Value is a measurement: Val plus or minus Sigma at one sigma.
type Value struct {
	Val   float64
	Sigma float64
}

// New builds a measurement. A negative uncertainty is folded to its magnitude,
// because a one-sigma interval has no sign.
func New(val, sigma float64) Value {
	if sigma < 0 {
		sigma = -sigma
	}
	return Value{Val: val, Sigma: sigma}
}

// Exact is a value known without uncertainty, such as a defined constant.
func Exact(val float64) Value { return Value{Val: val} }

// Finite reports whether both the value and its uncertainty are real numbers.
// A measurement that has picked up a NaN or an infinity somewhere upstream must
// not be reported as though it meant something.
func (v Value) Finite() bool {
	return !math.IsNaN(v.Val) && !math.IsInf(v.Val, 0) &&
		!math.IsNaN(v.Sigma) && !math.IsInf(v.Sigma, 0)
}

// Rel is the relative uncertainty. A value of zero has no relative
// uncertainty to speak of, so it answers zero rather than an infinity.
func (v Value) Rel() float64 {
	if v.Val == 0 {
		return 0
	}
	return math.Abs(v.Sigma / v.Val)
}

// Percent is the relative uncertainty in percent.
func (v Value) Percent() float64 { return 100 * v.Rel() }

// Add adds two independent measurements.
func (v Value) Add(o Value) Value {
	return Value{Val: v.Val + o.Val, Sigma: math.Hypot(v.Sigma, o.Sigma)}
}

// Sub subtracts one independent measurement from another.
func (v Value) Sub(o Value) Value {
	return Value{Val: v.Val - o.Val, Sigma: math.Hypot(v.Sigma, o.Sigma)}
}

// Mul multiplies two independent measurements, adding relative uncertainties in
// quadrature.
func (v Value) Mul(o Value) Value {
	val := v.Val * o.Val
	return Value{Val: val, Sigma: math.Abs(val) * math.Hypot(v.Rel(), o.Rel())}
}

// Div divides one independent measurement by another.
func (v Value) Div(o Value) Value {
	if o.Val == 0 {
		return Value{Val: math.NaN(), Sigma: math.NaN()}
	}
	val := v.Val / o.Val
	return Value{Val: val, Sigma: math.Abs(val) * math.Hypot(v.Rel(), o.Rel())}
}

// Scale multiplies a measurement by a number known exactly.
func (v Value) Scale(k float64) Value {
	return Value{Val: k * v.Val, Sigma: math.Abs(k) * v.Sigma}
}

// Log1p is the natural logarithm of one plus the value, which is the step that
// turns an isochron slope into an age. The uncertainty follows from the
// derivative of the logarithm.
func (v Value) Log1p() Value {
	if v.Val <= -1 {
		return Value{Val: math.NaN(), Sigma: math.NaN()}
	}
	return Value{Val: math.Log1p(v.Val), Sigma: v.Sigma / (1 + v.Val)}
}

// Within reports whether another measurement agrees with this one inside the
// given number of combined sigmas.
func (v Value) Within(o Value, sigmas float64) bool {
	spread := math.Hypot(v.Sigma, o.Sigma)
	if spread == 0 {
		return v.Val == o.Val
	}
	return math.Abs(v.Val-o.Val) <= sigmas*spread
}

// String prints a measurement with a number of decimals chosen from the size of
// the uncertainty, so that the digits shown are the digits that mean something.
func (v Value) String() string {
	return fmt.Sprintf("%s +/- %s", trim(v.Val, v.Sigma), trim(v.Sigma, v.Sigma))
}

// Round prints only the value, at the precision the uncertainty justifies.
func (v Value) Round() string { return trim(v.Val, v.Sigma) }

func trim(val, sigma float64) string {
	if math.IsNaN(val) || math.IsInf(val, 0) {
		return fmt.Sprintf("%v", val)
	}
	digits := 6
	if sigma > 0 && !math.IsInf(sigma, 0) {
		digits = int(math.Ceil(-math.Log10(sigma))) + 1
		if digits < 0 {
			digits = 0
		}
		if digits > 12 {
			digits = 12
		}
	}
	return strings.TrimSpace(fmt.Sprintf("%.*f", digits, val))
}

// WeightedMean combines independent measurements of the same quantity by
// inverse-variance weighting and reports the mean squared weighted deviation
// with it. An MSWD near one says the scatter is what the stated uncertainties
// lead you to expect; much above one says something other than analytical
// error is present.
func WeightedMean(values []Value) (Value, float64, error) {
	if len(values) == 0 {
		return Value{}, 0, fmt.Errorf("a weighted mean needs at least one value")
	}
	sumW, sumWX := 0.0, 0.0
	for i, v := range values {
		if v.Sigma <= 0 {
			return Value{}, 0, fmt.Errorf("value %d has an uncertainty of %g; a weight cannot be formed from it", i+1, v.Sigma)
		}
		w := 1 / (v.Sigma * v.Sigma)
		sumW += w
		sumWX += w * v.Val
	}
	mean := Value{Val: sumWX / sumW, Sigma: 1 / math.Sqrt(sumW)}
	if len(values) == 1 {
		return mean, 0, nil
	}
	chi2 := 0.0
	for _, v := range values {
		d := (v.Val - mean.Val) / v.Sigma
		chi2 += d * d
	}
	return mean, chi2 / float64(len(values)-1), nil
}
