// Package decay holds the radioactive decay systems an isochron can be read
// against, and turns a slope into an age.
//
// An isochron slope is the accumulated daughter-to-parent ratio, so the age
// follows from the decay law: the slope equals exp(lambda*t) - 1, and therefore
// the age is ln(1 + slope) / lambda. Writing the age as slope/lambda is only the
// first term of that logarithm; it is close for young rocks and badly wrong for
// old ones, which is exactly the range this kind of tool is used in.
package decay

import (
	"fmt"
	"math"
	"sort"
	"strings"
)

// System is one parent-daughter decay scheme with the constant it is dated by.
type System struct {
	// Code is the short name used on the command line and in data files.
	Code string
	// Name is what the scheme is called.
	Name string
	// Parent and Daughter are the nuclides.
	Parent   string
	Daughter string
	// Axes is the pair of ratios an isochron for this system is plotted on.
	Axes string
	// Lambda is the decay constant in reciprocal years.
	Lambda float64
	// LambdaErr is the one-sigma uncertainty on the decay constant.
	LambdaErr float64
}

// HalfLife is the half life in years.
func (s System) HalfLife() float64 { return math.Ln2 / s.Lambda }

// String prints the system the way a report header does.
func (s System) String() string {
	return fmt.Sprintf("%s (%s -> %s), lambda %.6g /yr, half life %.4g yr",
		s.Name, s.Parent, s.Daughter, s.Lambda, s.HalfLife())
}

var table = map[string]System{
	"rb-sr": {
		Code: "rb-sr", Name: "rubidium-strontium",
		Parent: "87Rb", Daughter: "87Sr", Axes: "87Rb/86Sr vs 87Sr/86Sr",
		Lambda: 1.3972e-11, LambdaErr: 0.0045e-11,
	},
	"sm-nd": {
		Code: "sm-nd", Name: "samarium-neodymium",
		Parent: "147Sm", Daughter: "143Nd", Axes: "147Sm/144Nd vs 143Nd/144Nd",
		Lambda: 6.54e-12, LambdaErr: 0.05e-12,
	},
	"lu-hf": {
		Code: "lu-hf", Name: "lutetium-hafnium",
		Parent: "176Lu", Daughter: "176Hf", Axes: "176Lu/177Hf vs 176Hf/177Hf",
		Lambda: 1.867e-11, LambdaErr: 0.008e-11,
	},
	"re-os": {
		Code: "re-os", Name: "rhenium-osmium",
		Parent: "187Re", Daughter: "187Os", Axes: "187Re/188Os vs 187Os/188Os",
		Lambda: 1.666e-11, LambdaErr: 0.017e-11,
	},
	"u-pb-238": {
		Code: "u-pb-238", Name: "uranium-lead (238U)",
		Parent: "238U", Daughter: "206Pb", Axes: "238U/204Pb vs 206Pb/204Pb",
		Lambda: 1.55125e-10, LambdaErr: 0.00083e-10,
	},
	"u-pb-235": {
		Code: "u-pb-235", Name: "uranium-lead (235U)",
		Parent: "235U", Daughter: "207Pb", Axes: "235U/204Pb vs 207Pb/204Pb",
		Lambda: 9.8485e-10, LambdaErr: 0.0067e-10,
	},
	"th-pb": {
		Code: "th-pb", Name: "thorium-lead",
		Parent: "232Th", Daughter: "208Pb", Axes: "232Th/204Pb vs 208Pb/204Pb",
		Lambda: 4.9475e-11, LambdaErr: 0.025e-11,
	},
	"k-ar": {
		Code: "k-ar", Name: "potassium-argon (total decay)",
		Parent: "40K", Daughter: "40Ar+40Ca", Axes: "40K/36Ar vs 40Ar/36Ar",
		Lambda: 5.543e-10, LambdaErr: 0.010e-10,
	},
}

// Of looks a decay system up by code. It answers with nothing when the code is
// not tabulated: a laboratory can measure a system this tool has no constant
// for, and such a data set can still be fitted, it just cannot be dated.
func Of(code string) *System {
	held, ok := table[normalise(code)]
	if !ok {
		return nil
	}
	out := held
	return &out
}

// Known reports whether a decay constant is tabulated for a code.
func Known(code string) bool {
	_, ok := table[normalise(code)]
	return ok
}

// All lists the tabulated systems in code order.
func All() []System {
	codes := make([]string, 0, len(table))
	for code := range table {
		codes = append(codes, code)
	}
	sort.Strings(codes)
	out := make([]System, 0, len(codes))
	for _, code := range codes {
		out = append(out, table[code])
	}
	return out
}

// Codes lists the tabulated codes in order.
func Codes() []string {
	out := make([]string, 0, len(table))
	for code := range table {
		out = append(out, code)
	}
	sort.Strings(out)
	return out
}

func normalise(code string) string {
	return strings.ToLower(strings.TrimSpace(code))
}

// AgeFromSlope turns an isochron slope into an age in years. A slope of minus
// one or less cannot come from accumulation and is refused.
func (s System) AgeFromSlope(slope float64) (float64, error) {
	if math.IsNaN(slope) {
		return 0, fmt.Errorf("a slope of %v gives no age", slope)
	}
	if slope <= -1 {
		return 0, fmt.Errorf("a slope of %g cannot come from radiogenic ingrowth", slope)
	}
	return math.Log1p(slope) / s.Lambda, nil
}

// SlopeFromAge is the slope an isochron of this age has, which is the inverse of
// AgeFromSlope.
func (s System) SlopeFromAge(age float64) float64 {
	return math.Expm1(s.Lambda * age)
}

// AgeError propagates a slope uncertainty into the age, holding the decay
// constant fixed. The derivative of ln(1+m)/lambda is 1/((1+m)*lambda).
func (s System) AgeError(slope, slopeErr float64) float64 {
	if slope <= -1 {
		return math.NaN()
	}
	return math.Abs(slopeErr) / ((1 + slope) * s.Lambda)
}

// AgeErrorWithLambda propagates the slope uncertainty and the uncertainty on the
// decay constant together, which is what a comparison between two decay systems
// has to use.
func (s System) AgeErrorWithLambda(slope, slopeErr float64) float64 {
	age, err := s.AgeFromSlope(slope)
	if err != nil {
		return math.NaN()
	}
	fromSlope := s.AgeError(slope, slopeErr)
	fromLambda := age * s.LambdaErr / s.Lambda
	return math.Hypot(fromSlope, fromLambda)
}

// Elapsed is the fraction of a parent nuclide left after a span of years.
func (s System) Elapsed(years float64) float64 {
	return math.Exp(-s.Lambda * years)
}

// Render prints the tabulated systems.
func Render() string {
	var b strings.Builder
	fmt.Fprintf(&b, "%-10s %-32s %-26s %14s %14s\n", "code", "system", "axes", "lambda /yr", "half life yr")
	for _, s := range All() {
		fmt.Fprintf(&b, "%-10s %-32s %-26s %14.6g %14.5g\n",
			s.Code, s.Name, s.Axes, s.Lambda, s.HalfLife())
	}
	return b.String()
}

// Ga turns years into billions of years, which is the unit ages are quoted in.
func Ga(years float64) float64 { return years / 1e9 }

// Ma turns years into millions of years.
func Ma(years float64) float64 { return years / 1e6 }
