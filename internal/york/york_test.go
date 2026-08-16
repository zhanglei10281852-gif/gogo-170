package york

import (
	"errors"
	"math"
	"testing"
)

// weightedLeastSquares is an independent ordinary weighted fit on y alone. When
// the x uncertainties are made negligible the two-error fit has to agree with
// it, which is the strongest check available without an external reference.
func weightedLeastSquares(points []Point) (slope, intercept float64) {
	sw, swx, swy, swxx, swxy := 0.0, 0.0, 0.0, 0.0, 0.0
	for _, p := range points {
		w := 1 / (p.SigmaY * p.SigmaY)
		sw += w
		swx += w * p.X
		swy += w * p.Y
		swxx += w * p.X * p.X
		swxy += w * p.X * p.Y
	}
	denom := sw*swxx - swx*swx
	slope = (sw*swxy - swx*swy) / denom
	intercept = (swy*swxx - swx*swxy) / denom
	return slope, intercept
}

func line(xs []float64, slope, intercept, sigmaX, sigmaY float64) []Point {
	out := make([]Point, 0, len(xs))
	for i, x := range xs {
		out = append(out, Point{
			Label: string(rune('A' + i)), X: x, SigmaX: sigmaX,
			Y: intercept + slope*x, SigmaY: sigmaY,
		})
	}
	return out
}

func TestExactlyCollinearPointsGiveTheExactLine(t *testing.T) {
	points := line([]float64{0.5, 1.25, 2.0, 3.5, 4.75}, 0.0516, 0.7005, 0.002, 4e-5)
	fit, err := Line(points)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	if math.Abs(fit.Slope-0.0516) > 1e-12 {
		t.Fatalf("slope=%.15g, want 0.0516", fit.Slope)
	}
	if math.Abs(fit.Intercept-0.7005) > 1e-12 {
		t.Fatalf("intercept=%.15g, want 0.7005", fit.Intercept)
	}
	if fit.MSWD > 1e-20 {
		t.Fatalf("mswd=%g, want 0 for points that lie exactly on a line", fit.MSWD)
	}
	if fit.N != 5 || fit.Iterations < 1 {
		t.Fatalf("n=%d iterations=%d", fit.N, fit.Iterations)
	}
	for i, r := range fit.Residuals {
		if math.Abs(r) > 1e-15 {
			t.Fatalf("residual %d is %g", i, r)
		}
	}
}

func TestNegligibleXErrorsReduceToWeightedLeastSquares(t *testing.T) {
	points := []Point{
		{Label: "A", X: 0.512, SigmaX: 1e-9, Y: 0.726972, SigmaY: 4.0e-5},
		{Label: "B", X: 0.879, SigmaX: 1e-9, Y: 0.745764, SigmaY: 4.0e-5},
		{Label: "C", X: 1.416, SigmaX: 1e-9, Y: 0.773585, SigmaY: 6.0e-5},
		{Label: "D", X: 1.902, SigmaX: 1e-9, Y: 0.798516, SigmaY: 3.0e-5},
		{Label: "E", X: 2.437, SigmaX: 1e-9, Y: 0.826294, SigmaY: 5.0e-5},
	}
	fit, err := Line(points)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	wantSlope, wantIntercept := weightedLeastSquares(points)
	if math.Abs(fit.Slope-wantSlope) > 1e-9*math.Abs(wantSlope) {
		t.Fatalf("slope=%.12g, weighted least squares gives %.12g", fit.Slope, wantSlope)
	}
	if math.Abs(fit.Intercept-wantIntercept) > 1e-9*math.Abs(wantIntercept) {
		t.Fatalf("intercept=%.12g, weighted least squares gives %.12g", fit.Intercept, wantIntercept)
	}
}

func TestScatterOfOneSigmaGivesAnMSWDNearOne(t *testing.T) {
	// Displace every point by exactly one of its own sigmas, alternating sign.
	points := line([]float64{1, 2, 3, 4, 5, 6, 7, 8}, 0.4, 1.2, 1e-9, 0.05)
	for i := range points {
		if i%2 == 0 {
			points[i].Y += 0.05
		} else {
			points[i].Y -= 0.05
		}
	}
	fit, err := Line(points)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	if fit.MSWD < 0.9 || fit.MSWD > 1.6 {
		t.Fatalf("mswd=%g, want it near one for one-sigma scatter", fit.MSWD)
	}
}

func TestSlopeUncertaintyScalesWithTheStatedUncertainties(t *testing.T) {
	base := line([]float64{1, 2, 3, 4, 5}, 0.5, 0.1, 1e-9, 0.02)
	tight, err := Line(base)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	loose := line([]float64{1, 2, 3, 4, 5}, 0.5, 0.1, 1e-9, 0.20)
	wide, err := Line(loose)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	// Ten times the uncertainty on every point means ten times the uncertainty on
	// the slope.
	if math.Abs(wide.SlopeErr/tight.SlopeErr-10) > 1e-6 {
		t.Fatalf("slope errors are %g and %g, a ratio of %g",
			tight.SlopeErr, wide.SlopeErr, wide.SlopeErr/tight.SlopeErr)
	}
	if tight.SlopeErr <= 0 || wide.InterceptErr <= 0 {
		t.Fatalf("uncertainties must be positive: %g and %g", tight.SlopeErr, wide.InterceptErr)
	}
}

func TestCorrelationIsAccepted(t *testing.T) {
	points := line([]float64{1, 2, 3, 4, 5}, 0.5, 0.1, 0.01, 0.02)
	for i := range points {
		points[i].Corr = 0.7
	}
	fit, err := Line(points)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	if math.Abs(fit.Slope-0.5) > 1e-9 {
		t.Fatalf("slope=%.12g, want 0.5", fit.Slope)
	}
}

func TestWorstFindsTheAnalysisFurthestFromTheLine(t *testing.T) {
	points := line([]float64{1, 2, 3, 4, 5}, 0.5, 0.1, 1e-9, 0.02)
	points[3].Y += 0.20 // ten sigma out
	fit, err := Line(points)
	if err != nil {
		t.Fatalf("Line: %v", err)
	}
	index, sigmas := fit.Worst(points)
	if index != 3 {
		t.Fatalf("worst=%d, want 3", index)
	}
	if sigmas < 4 {
		t.Fatalf("the outlier sits %g sigma out", sigmas)
	}
	if fit.MSWD < 5 {
		t.Fatalf("mswd=%g, want it well above one with a ten-sigma outlier", fit.MSWD)
	}
	if index, _ := fit.Worst(points[:2]); index != -1 {
		t.Fatalf("a mismatched point list should answer -1, got %d", index)
	}
}

func TestPredictAndResidual(t *testing.T) {
	fit := Fit{Slope: 2, Intercept: 1}
	if got := fit.Predict(3); got != 7 {
		t.Fatalf("predict=%g, want 7", got)
	}
	if got := fit.Residual(Point{X: 3, Y: 10}); got != 3 {
		t.Fatalf("residual=%g, want 3", got)
	}
	if got := fit.String(); got == "" {
		t.Fatalf("a fit should print something")
	}
}

func TestFitsThatAreRefused(t *testing.T) {
	good := line([]float64{1, 2, 3}, 0.5, 0.1, 0.01, 0.02)

	if _, err := Line(good[:2]); !errors.Is(err, ErrTooFewPoints) {
		t.Fatalf("err=%v, want ErrTooFewPoints", err)
	}

	zeroY := line([]float64{1, 2, 3}, 0.5, 0.1, 0.01, 0.02)
	zeroY[1].SigmaY = 0
	if _, err := Line(zeroY); !errors.Is(err, ErrNonPositiveSigma) {
		t.Fatalf("err=%v, want ErrNonPositiveSigma", err)
	}
	negativeX := line([]float64{1, 2, 3}, 0.5, 0.1, 0.01, 0.02)
	negativeX[2].SigmaX = -0.01
	if _, err := Line(negativeX); !errors.Is(err, ErrNonPositiveSigma) {
		t.Fatalf("err=%v, want ErrNonPositiveSigma", err)
	}

	for _, r := range []float64{1, -1, 1.5, -2} {
		bad := line([]float64{1, 2, 3}, 0.5, 0.1, 0.01, 0.02)
		bad[0].Corr = r
		if _, err := Line(bad); !errors.Is(err, ErrBadCorrelation) {
			t.Fatalf("r=%g gave %v, want ErrBadCorrelation", r, err)
		}
	}

	vertical := []Point{
		{Label: "A", X: 1, SigmaX: 0.01, Y: 1, SigmaY: 0.02},
		{Label: "B", X: 1, SigmaX: 0.01, Y: 2, SigmaY: 0.02},
		{Label: "C", X: 1, SigmaX: 0.01, Y: 3, SigmaY: 0.02},
	}
	if _, err := Line(vertical); !errors.Is(err, ErrDegenerate) {
		t.Fatalf("err=%v, want ErrDegenerate", err)
	}
}
