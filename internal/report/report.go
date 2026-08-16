// Package report turns a fit or a step-heating run into the text a
// geochronologist reads.
//
// The numbers on their own are not the answer. A slope is only an age once a
// decay constant is named, an MSWD is only reassuring once it is compared with
// one, and a residual is only large once it is measured against the uncertainty
// it is supposed to lie inside. This package puts each number next to the thing
// that makes it mean something.
package report

import (
	"fmt"
	"math"
	"strings"

	"isochron/internal/decay"
	"isochron/internal/plateau"
	"isochron/internal/suite"
	"isochron/internal/york"
)

// Isochron renders a fitted line together with the age it implies.
func Isochron(s *suite.Suite, f york.Fit) string {
	about, age := describe(s.System, f)
	var b strings.Builder
	fmt.Fprintf(&b, "suite     %s\n", s.Name)
	if s.About != "" {
		fmt.Fprintf(&b, "about     %s\n", s.About)
	}
	fmt.Fprintf(&b, "system    %s\n", about)
	fmt.Fprintf(&b, "analyses  %d fitted of %d rows, settled in %d passes\n", f.N, s.Count(), f.Iterations)
	fmt.Fprintf(&b, "slope     %.8g +/- %.4g\n", f.Slope, f.SlopeErr)
	fmt.Fprintf(&b, "intercept %.8g +/- %.4g\n", f.Intercept, f.InterceptErr)
	fmt.Fprintf(&b, "mswd      %.4g  %s\n", f.MSWD, Verdict(f.MSWD))
	fmt.Fprintf(&b, "age       %s\n", age)
	return b.String()
}

// describe resolves the decay system a suite names and produces the two lines a
// report carries about it: what the system is, and what age its slope gives. A
// system with no tabulated decay constant is an ordinary thing to hold data for,
// so both lines say so plainly instead of guessing a constant.
func describe(code string, f york.Fit) (string, string) {
	system := decay.Of(code)
	if system == nil {
		shown := code
		if shown == "" {
			shown = "(none named)"
		}
		return fmt.Sprintf("%s, for which no decay constant is tabulated", shown),
			fmt.Sprintf("not available: no decay constant is tabulated for %s", shown)
	}
	about := fmt.Sprintf("%s (%s -> %s), lambda %.6g /yr, half life %.5g Ma",
		system.Name, system.Parent, system.Daughter, system.Lambda, decay.Ma(system.HalfLife()))
	years, err := system.AgeFromSlope(f.Slope)
	if err != nil {
		return about, fmt.Sprintf("not available: %v", err)
	}
	return about, fmt.Sprintf("%.6g +/- %.3g Ma (analytical), +/- %.3g Ma including lambda",
		decay.Ma(years),
		decay.Ma(system.AgeError(f.Slope, f.SlopeErr)),
		decay.Ma(system.AgeErrorWithLambda(f.Slope, f.SlopeErr)))
}

// Verdict puts an MSWD in words. An MSWD near one means the scatter about the
// line is the scatter the stated uncertainties predict; well above one means
// something beyond analytical error is present and the line is not a single
// isochron; well below one usually means the uncertainties were overstated.
func Verdict(mswd float64) string {
	switch {
	case math.IsNaN(mswd):
		return "(not a number: the fit did not produce a usable scatter)"
	case mswd < 0.3:
		return "(far below one: the stated uncertainties look too generous)"
	case mswd <= 2.5:
		return "(consistent with a single isochron)"
	case mswd <= 10:
		return "(above one: the scatter exceeds analytical error)"
	default:
		return "(far above one: these analyses do not lie on one line)"
	}
}

// Residuals renders each analysis against the line, in units of its own y
// uncertainty, which is how an outlier is spotted.
func Residuals(points []york.Point, f york.Fit) string {
	var b strings.Builder
	fmt.Fprintf(&b, "%-10s %12s %12s %12s %8s\n", "label", "y observed", "y fitted", "residual", "sigmas")
	for i, p := range points {
		if i >= len(f.Residuals) {
			break
		}
		z := math.NaN()
		if p.SigmaY > 0 {
			z = f.Residuals[i] / p.SigmaY
		}
		fmt.Fprintf(&b, "%-10s %12.8g %12.8g %12.3g %8.2f\n",
			label(p, i), p.Y, f.Predict(p.X), f.Residuals[i], z)
	}
	return b.String()
}

// Compare renders two fits of the same suite side by side, which is what
// dropping a suspect analysis is judged on.
func Compare(s *suite.Suite, before, after york.Fit, dropped string) string {
	var b strings.Builder
	_, beforeAge := describe(s.System, before)
	_, afterAge := describe(s.System, after)
	fmt.Fprintf(&b, "%-22s %14s %14s\n", "", "all analyses", "without "+dropped)
	fmt.Fprintf(&b, "%-22s %14d %14d\n", "analyses", before.N, after.N)
	fmt.Fprintf(&b, "%-22s %14.8g %14.8g\n", "slope", before.Slope, after.Slope)
	fmt.Fprintf(&b, "%-22s %14.4g %14.4g\n", "slope uncertainty", before.SlopeErr, after.SlopeErr)
	fmt.Fprintf(&b, "%-22s %14.8g %14.8g\n", "intercept", before.Intercept, after.Intercept)
	fmt.Fprintf(&b, "%-22s %14.4g %14.4g\n", "mswd", before.MSWD, after.MSWD)
	fmt.Fprintf(&b, "age with all analyses : %s\n", beforeAge)
	fmt.Fprintf(&b, "age without %-9s: %s\n", dropped, afterAge)
	return b.String()
}

// Plateau renders a step-heating run and the plateau read from it.
func Plateau(s *suite.Suite, steps []plateau.Step, result plateau.Result, ok bool) string {
	var b strings.Builder
	fmt.Fprintf(&b, "run       %s\n", s.Name)
	if s.About != "" {
		fmt.Fprintf(&b, "about     %s\n", s.About)
	}
	fmt.Fprintf(&b, "rule      %d or more adjacent steps, all within %.0f sigma of their mean, releasing %.0f%% of the 39Ar\n",
		plateau.MinSteps, plateau.Tolerance, 100*plateau.MinFraction)
	b.WriteString(plateau.Render(steps, result, ok))
	if ok {
		fmt.Fprintf(&b, "mswd      %.4g  %s\n", result.MSWD, Verdict(result.MSWD))
	}
	return b.String()
}

func label(p york.Point, i int) string {
	if p.Label != "" {
		return p.Label
	}
	return fmt.Sprintf("#%d", i+1)
}
